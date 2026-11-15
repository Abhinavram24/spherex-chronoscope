(() => {
  const state = {
    exploreData: null,
    spectrumData: null,
    viewMode: "blink",
    frameIdx: 0,
    isPlaying: true,
    fps: 2.0,
    blinkTimer: null,
    aladin: null,
    gaiaLayer: null,
    wiseLayer: null,
    selectedPixel: null,
    uiRevisionKey: "init",
    viewerClickBound: false,
    aladinFallbackTried: false,
    skyFallbackActive: false,
  };

  const ARRAY_BAND_SHADES = [
    { id: 1, x0: 0.75, x1: 1.11, color: "rgba(56, 189, 248, 0.08)", label: "Arr 1" },
    { id: 2, x0: 1.11, x1: 1.64, color: "rgba(34, 211, 238, 0.08)", label: "Arr 2" },
    { id: 3, x0: 1.64, x1: 2.42, color: "rgba(52, 211, 153, 0.08)", label: "Arr 3" },
    { id: 4, x0: 2.42, x1: 3.82, color: "rgba(250, 204, 21, 0.08)", label: "Arr 4" },
    { id: 5, x0: 3.82, x1: 4.42, color: "rgba(251, 146, 60, 0.08)", label: "Arr 5" },
    { id: 6, x0: 4.42, x1: 5.00, color: "rgba(244, 63, 94, 0.08)", label: "Arr 6" },
  ];

  const MOLECULAR_BANDS = [
    { label: "H2O", x: 1.40, color: "#38bdf8" },
    { label: "CH4", x: 1.66, color: "#a78bfa" },
    { label: "H2O", x: 1.90, color: "#38bdf8" },
    { label: "CH4/CO", x: 2.28, color: "#f472b6" },
    { label: "H2O", x: 2.75, color: "#38bdf8" },
    { label: "CH4", x: 3.32, color: "#a78bfa" },
    { label: "CO2", x: 4.26, color: "#fb923c" },
    { label: "CO", x: 4.67, color: "#facc15" },
  ];

  const el = (id) => document.getElementById(id);

  function applyStretch(matrix, stretchMode, pLow, pHigh) {
    const scale = Math.max(pHigh - pLow, 0.05);
    return matrix.map((row) =>
      row.map((v) => {
        if (v === null || v === undefined || Number.isNaN(v)) return null;
        const norm = (v - pLow) / scale;
        if (stretchMode === "asinh") return Math.asinh(Math.max(norm, -0.5) * 6.0);
        if (stretchMode === "log") return Math.log10(Math.max(norm, 0.0) * 30.0 + 1.0);
        return v;
      })
    );
  }

  function loadScript(src) {
    return new Promise((resolve, reject) => {
      const s = document.createElement("script");
      s.src = src;
      s.onload = resolve;
      s.onerror = reject;
      document.head.appendChild(s);
    });
  }

  function loadCss(href) {
    const l = document.createElement("link");
    l.rel = "stylesheet";
    l.href = href;
    document.head.appendChild(l);
  }

  function startAladinInstance(raDeg, decDeg, fovArcmin) {
    try {
      const AObj = window.A;
      state.skyFallbackActive = false;
      state.aladin = AObj.aladin("#aladin-lite-div", {
        survey: "P/allWISE/color",
        fov: fovArcmin / 60.0,
        target: `${raDeg} ${decDeg}`,
        showReticle: true,
        showCooGridControl: true,
        showLayersControl: true,
        showGotoControl: false,
      });
      state.gaiaLayer = AObj.catalog({ name: "Gaia DR3", sourceSize: 14, color: "#22d3ee", shape: "circle" });
      state.wiseLayer = AObj.catalog({ name: "AllWISE", sourceSize: 12, color: "#facc15", shape: "square" });
      state.aladin.addCatalog(state.gaiaLayer);
      state.aladin.addCatalog(state.wiseLayer);
      el("aladin-offline-note").classList.add("hidden");
      if (state.exploreData) syncAladinOverlays();
    } catch (_) {
      activateSkyContextFallback();
    }
  }

  function activateSkyContextFallback() {
    state.aladin = null;
    state.skyFallbackActive = true;
    el("aladin-offline-note").classList.remove("hidden");
    el("aladin-offline-note").textContent =
      "CDS Aladin (.fr) blocked on current network — Interactive J2000 Sky-Context Map (AllWISE + Gaia DR3) active.";
    renderSkyContextFallback();
  }

  function renderSkyContextFallback() {
    if (!state.skyFallbackActive || !state.exploreData) return;
    const info = state.exploreData.target_info;
    const cats = state.exploreData.catalogs;
    const halfDecDeg = (info.fov_arcmin / 60.0) * 0.58;
    const cosDec = Math.max(Math.cos((info.dec_deg * Math.PI) / 180.0), 0.15);
    const halfRaDeg = halfDecDeg / cosDec;
    const boxHalfDec = (info.fov_arcmin / 60.0) * 0.5;
    const boxHalfRa = boxHalfDec / cosDec;

    const traces = [];
    const shapes = [
      {
        type: "rect",
        x0: info.ra_deg - boxHalfRa,
        x1: info.ra_deg + boxHalfRa,
        y0: info.dec_deg - boxHalfDec,
        y1: info.dec_deg + boxHalfDec,
        line: { color: "#38bdf8", width: 1.4, dash: "dash" },
        fillcolor: "rgba(56, 189, 248, 0.04)",
      },
      {
        type: "line",
        x0: info.ra_deg - boxHalfRa * 0.15,
        x1: info.ra_deg + boxHalfRa * 0.15,
        y0: info.dec_deg,
        y1: info.dec_deg,
        line: { color: "#94a3b8", width: 1 },
      },
      {
        type: "line",
        x0: info.ra_deg,
        x1: info.ra_deg,
        y0: info.dec_deg - boxHalfDec * 0.15,
        y1: info.dec_deg + boxHalfDec * 0.15,
        line: { color: "#94a3b8", width: 1 },
      },
    ];

    if (el("chk-wise").checked && cats.wise.length > 0) {
      traces.push({
        type: "scatter",
        mode: "markers",
        name: "AllWISE (2010)",
        x: cats.wise.map((s) => s.ra),
        y: cats.wise.map((s) => s.dec),
        text: cats.wise.map((s) => `${s.id}<br>RA: ${s.ra.toFixed(5)}°, Dec: ${s.dec.toFixed(5)}°<br>${s.color_label}`),
        marker: {
          symbol: "diamond",
          size: cats.wise.map((s) => Math.max(7, 17 - (s.mag_primary || 12) * 0.65)),
          color: "#facc15",
          opacity: 0.9,
          line: { color: "#fef08a", width: 1 },
        },
        hovertemplate: "%{text}<extra></extra>",
      });
    }

    if (el("chk-gaia").checked && cats.gaia.length > 0) {
      traces.push({
        type: "scatter",
        mode: "markers",
        name: "Gaia DR3 (2016)",
        x: cats.gaia.map((s) => s.ra),
        y: cats.gaia.map((s) => s.dec),
        text: cats.gaia.map((s) => `${s.id}<br>RA: ${s.ra.toFixed(5)}°, Dec: ${s.dec.toFixed(5)}°<br>${s.color_label}<br>PM: (${s.pmra}, ${s.pmdec}) mas/yr`),
        marker: {
          symbol: "circle-open",
          size: cats.gaia.map((s) => Math.max(8, 19 - (s.mag_primary || 13) * 0.65)),
          color: "#22d3ee",
          line: { color: "#22d3ee", width: 2 },
        },
        hovertemplate: "%{text}<extra></extra>",
      });

      const movingPts = cats.gaia.filter((s) => Math.hypot(s.pmra, s.pmdec) > 50);
      if (movingPts.length > 0) {
        traces.push({
          type: "scatter",
          mode: "markers",
          name: "SPHEREx Epoch (2026)",
          x: movingPts.map((s) => s.ra_epoch),
          y: movingPts.map((s) => s.dec_epoch),
          text: movingPts.map((s) => `${s.id} (2026 Pos)<br>RA: ${s.ra_epoch.toFixed(5)}°, Dec: ${s.dec_epoch.toFixed(5)}°`),
          marker: { symbol: "star", size: 12, color: "#34d399" },
          hovertemplate: "%{text}<extra></extra>",
        });
      }
      cats.gaia.forEach((s) => {
        if (Math.hypot(s.ra_epoch - s.ra, s.dec_epoch - s.dec) > 1e-5) {
          shapes.push({
            type: "line",
            x0: s.ra,
            y0: s.dec,
            x1: s.ra_epoch,
            y1: s.dec_epoch,
            line: { color: "#22d3ee", width: 1.8, dash: "dot" },
          });
        }
      });
    }

    Plotly.react(
      el("aladin-lite-div"),
      traces,
      {
        paper_bgcolor: "#020617",
        plot_bgcolor: "#030712",
        margin: { l: 55, r: 16, t: 28, b: 40 },
        title: { text: `J2000 Sky Context (${info.fov_arcmin}' FOV • East Left)`, font: { size: 11, color: "#94a3b8" } },
        xaxis: {
          title: "Right Ascension (deg)",
          range: [info.ra_deg + halfRaDeg, info.ra_deg - halfRaDeg],
          color: "#94a3b8",
          gridcolor: "rgba(148,163,184,0.14)",
          tickformat: ".3f",
        },
        yaxis: {
          title: "Declination (deg)",
          range: [info.dec_deg - halfDecDeg, info.dec_deg + halfDecDeg],
          color: "#94a3b8",
          gridcolor: "rgba(148,163,184,0.14)",
          tickformat: ".3f",
        },
        legend: { orientation: "h", y: -0.18, font: { color: "#cbd5e1", size: 10 } },
        shapes,
      },
      { responsive: true, displaylogo: false }
    );
  }

  async function initAladin(raDeg, decDeg, fovArcmin, attempt = 0) {
    const AObj = window.A;
    if (typeof AObj !== "undefined" && (AObj.init || AObj.aladin)) {
      if (AObj.init && typeof AObj.init.then === "function") {
        AObj.init.then(() => startAladinInstance(raDeg, decDeg, fovArcmin));
      } else {
        startAladinInstance(raDeg, decDeg, fovArcmin);
      }
      return;
    }

    if (attempt < 8) {
      setTimeout(() => initAladin(raDeg, decDeg, fovArcmin, attempt + 1), 250);
      return;
    }

    if (!state.aladinFallbackTried) {
      state.aladinFallbackTried = true;
      try {
        loadCss("https://aladin.u-strasbg.fr/AladinLite/api/v2/latest/aladin.min.css");
        if (typeof window.jQuery === "undefined") {
          await loadScript("https://code.jquery.com/jquery-3.7.1.min.js");
        }
        await loadScript("https://aladin.u-strasbg.fr/AladinLite/api/v2/latest/aladin.min.js");
        if (typeof window.A !== "undefined" && window.A.aladin) {
          startAladinInstance(raDeg, decDeg, fovArcmin);
          return;
        }
      } catch (_) {}
    }

    activateSkyContextFallback();
  }

  function clearCatalogLayer(layer) {
    if (!layer) return;
    if (typeof layer.removeAll === "function") layer.removeAll();
    else if (typeof layer.clear === "function") layer.clear();
  }

  function syncAladinOverlays() {
    if (state.skyFallbackActive) {
      renderSkyContextFallback();
      return;
    }
    if (!state.aladin || !state.exploreData || typeof window.A === "undefined") return;
    try {
      const info = state.exploreData.target_info;
      const fovDeg = info.fov_arcmin / 60.0;
      state.aladin.gotoRaDec(info.ra_deg, info.dec_deg);
      if (typeof state.aladin.setFoV === "function") state.aladin.setFoV(fovDeg);
      else if (typeof state.aladin.setFov === "function") state.aladin.setFov(fovDeg);

      const cats = state.exploreData.catalogs;
      if (state.gaiaLayer) {
        clearCatalogLayer(state.gaiaLayer);
        if (el("chk-gaia").checked) {
          state.gaiaLayer.addSources(cats.gaia.map((s) => window.A.source(s.ra, s.dec, { name: s.id, info: s.color_label })));
          state.gaiaLayer.show();
        } else state.gaiaLayer.hide();
      }
      if (state.wiseLayer) {
        clearCatalogLayer(state.wiseLayer);
        if (el("chk-wise").checked) {
          state.wiseLayer.addSources(cats.wise.map((s) => window.A.source(s.ra, s.dec, { name: s.id, info: s.color_label })));
          state.wiseLayer.show();
        } else state.wiseLayer.hide();
      }
    } catch (_) {}
  }

  function buildUrlWithParams(data) {
    const url = new URL(window.location.href);
    url.searchParams.set("ra", data.target_info.ra_deg.toFixed(6));
    url.searchParams.set("dec", data.target_info.dec_deg.toFixed(6));
    url.searchParams.set("fov", Number(data.target_info.fov_arcmin).toFixed(1));
    url.searchParams.set("array", data.array_info.selection);
    url.searchParams.set("view", state.viewMode);
    url.searchParams.set("mode", el("data-mode-select").value);
    return url.toString();
  }

  async function loadTestTargets() {
    const resp = await fetch("/api/targets");
    const json = await resp.json();
    const bar = el("test-targets-bar");
    bar.innerHTML = "";
    json.targets.forEach((t) => {
      const btn = document.createElement("button");
      btn.className = "px-2.5 py-1 text-xs rounded-md bg-slate-800 hover:bg-cyan-700/60 text-slate-200 border border-slate-700 transition";
      btn.textContent = t.name;
      btn.title = `${t.category} (${t.ra_hms}, ${t.dec_dms})`;
      btn.addEventListener("click", () => {
        el("input-query").value = t.name;
        el("input-ra").value = t.ra_hms;
        el("input-dec").value = t.dec_dms;
        runExplore({ query: t.name });
      });
      bar.appendChild(btn);
    });
  }

  function populateEpochSelectors(epochs, selA, selB) {
    const aSel = el("select-epoch-a");
    const bSel = el("select-epoch-b");
    aSel.innerHTML = "";
    bSel.innerHTML = "";
    epochs.forEach((ep) => {
      aSel.add(new Option(`${ep.epoch_id} (${ep.date_obs})`, ep.epoch_id));
      bSel.add(new Option(`${ep.epoch_id} (${ep.date_obs})`, ep.epoch_id));
    });
    aSel.value = selA;
    bSel.value = selB;
  }

  async function runExplore(override = {}) {
    stopBlinkTimer();
    const params = new URLSearchParams({
      fov: el("select-fov").value || "5.0",
      array: el("select-array").value || "all",
      mode: el("data-mode-select").value || "auto",
      epoch_a: el("select-epoch-a").value || "DR1",
      epoch_b: el("select-epoch-b").value || "QR3",
      diff_alpha: el("slider-alpha").value || "1.0",
    });
    if (override.query) params.set("query", override.query);
    else {
      params.set("ra", el("input-ra").value.trim());
      params.set("dec", el("input-dec").value.trim());
    }

    el("summary-title").textContent = "Loading & aligning SPHEREx epochs...";
    const resp = await fetch(`/api/explore?${params.toString()}`);
    if (!resp.ok) {
      const err = await resp.json();
      alert((typeof err.detail === "string" ? err.detail : JSON.stringify(err.detail)) || "Failed to load sky patch");
      return;
    }
    const data = await resp.json();
    state.exploreData = data;
    state.frameIdx = 0;
    state.uiRevisionKey = `${data.target_info.ra_deg}_${data.target_info.dec_deg}_${data.target_info.fov_arcmin}`;

    el("input-ra").value = data.target_info.ra_hms;
    el("input-dec").value = data.target_info.dec_dms;
    el("fov-transfer-badge").textContent = `${data.target_info.fov_arcmin}' (${data.target_info.nx}x${data.target_info.ny}px ~${data.target_info.est_transfer_mb}MB)`;
    el("snr-gain-badge").textContent = `SNR ${data.array_info.snr_gain}x`;
    window.history.replaceState({}, "", buildUrlWithParams(data));

    populateEpochSelectors(data.epochs, data.subtraction.epoch_a, data.subtraction.epoch_b);
    el("slider-frame").max = Math.max(0, data.epochs.length - 1);
    el("slider-frame").value = 0;

    el("summary-title").textContent = `${data.target_info.matched_name} (${data.target_info.ra_hms}, ${data.target_info.dec_dms})`;
    el("summary-subtitle").textContent = `${data.target_info.notes} | ${data.array_info.label}`;
    const srcMode = data.epochs[0].source_mode;
    el("source-mode-badge").textContent =
      srcMode === "live_irsa" ? "Live NASA IRSA SIAv2" : srcMode === "benchmark_fits" ? "Benchmark MEF FITS" : "Synthetic Sky Patch";

    renderMetadataAndLogs();
    renderMainViewer();
    syncAladinOverlays();

    const cx = Math.floor(data.target_info.nx / 2);
    const cy = Math.floor(data.target_info.ny / 2);
    state.selectedPixel = { x: cx, y: cy };
    await fetchAndPlotSpectrum(cx, cy);
    if (state.viewMode === "blink" && state.isPlaying) startBlinkTimer();
  }

  function renderMainViewer() {
    const data = state.exploreData;
    if (!data) return;

    const stretch = el("select-stretch").value;
    const cmap = el("select-cmap").value;
    let zRaw, colorscale = cmap, zmin = null, zmax = null, colorbarTitle = "MJy/sr", activeFlagsMatrix = null;

    if (state.viewMode === "blink") {
      const ep = data.epochs[state.frameIdx] || data.epochs[0];
      el("blink-frame-label").textContent = `${ep.epoch_id} • ${ep.date_obs}`;
      el("slider-frame").value = state.frameIdx;
      el("viewer-title").textContent = `Blink Comparator: ${ep.label} (${ep.date_obs})`;
      zRaw = applyStretch(ep.image, stretch, ep.p_low, ep.p_high);
      activeFlagsMatrix = ep.flag_mask;
    } else if (state.viewMode === "subtract") {
      const sub = data.subtraction;
      el("viewer-title").textContent = `Epoch Subtraction: ${sub.epoch_b} - ${sub.alpha.toFixed(2)} * ${sub.epoch_a}`;
      zRaw = sub.image;
      colorscale = "RdBu";
      zmin = -sub.symmetric_limit;
      zmax = sub.symmetric_limit;
      colorbarTitle = "Delta MJy/sr";
      activeFlagsMatrix = data.epochs[0].flag_mask;
    } else {
      const stk = data.coadd_all_epochs;
      el("viewer-title").textContent = `All-Epoch Co-Add (${stk.n_epochs} epochs • SNR ${stk.snr_gain}x)`;
      const ep0 = data.epochs[0];
      zRaw = applyStretch(stk.image, stretch, ep0.p_low, ep0.p_high);
      activeFlagsMatrix = ep0.flag_mask;
    }

    const traces = [{
      type: "heatmap",
      z: zRaw,
      colorscale,
      zmin,
      zmax,
      reversescale: colorscale === "RdBu",
      colorbar: { title: colorbarTitle, thickness: 12, tickfont: { color: "#cbd5e1", size: 10 } },
      hovertemplate: "X: %{x}, Y: %{y}<br>Value: %{z:.3f}<extra></extra>",
    }];
    const shapes = [];

    if (el("chk-gaia").checked && data.catalogs.gaia.length > 0) {
      traces.push({
        type: "scatter", mode: "markers", name: "Gaia DR3 (2016)",
        x: data.catalogs.gaia.map((s) => s.x), y: data.catalogs.gaia.map((s) => s.y),
        text: data.catalogs.gaia.map((s) => `${s.id}<br>${s.color_label}<br>PM: (${s.pmra}, ${s.pmdec}) mas/yr`),
        marker: { symbol: "circle-open", size: 12, color: "#22d3ee", line: { width: 1.8 } },
        hovertemplate: "%{text}<extra></extra>",
      });
      data.catalogs.gaia.forEach((s) => {
        if (Math.hypot(s.x_epoch - s.x, s.y_epoch - s.y) > 0.3) {
          shapes.push({ type: "line", x0: s.x, y0: s.y, x1: s.x_epoch, y1: s.y_epoch, line: { color: "#22d3ee", width: 1.5, dash: "dot" } });
        }
      });
    }

    if (el("chk-wise").checked && data.catalogs.wise.length > 0) {
      traces.push({
        type: "scatter", mode: "markers", name: "AllWISE (2010)",
        x: data.catalogs.wise.map((s) => s.x), y: data.catalogs.wise.map((s) => s.y),
        text: data.catalogs.wise.map((s) => `${s.id}<br>${s.color_label}`),
        marker: { symbol: "diamond-open", size: 11, color: "#facc15", line: { width: 1.6 } },
        hovertemplate: "%{text}<extra></extra>",
      });
    }

    if (el("chk-flags").checked && activeFlagsMatrix) {
      const fx = [], fy = [], ftxt = [];
      for (let y = 0; y < activeFlagsMatrix.length; y++) {
        for (let x = 0; x < activeFlagsMatrix[y].length; x++) {
          if (activeFlagsMatrix[y][x] > 0) {
            fx.push(x); fy.push(y); ftxt.push(`Bitmask: ${activeFlagsMatrix[y][x]}`);
          }
        }
      }
      if (fx.length > 0) {
        traces.push({
          type: "scatter", mode: "markers", name: "Contamination Flags", x: fx, y: fy, text: ftxt,
          marker: { symbol: "x", size: 6, color: "#fb7185" },
          hovertemplate: "Flagged (%{x}, %{y})<br>%{text}<extra></extra>",
        });
      }
    }

    if (state.selectedPixel) {
      traces.push({
        type: "scatter", mode: "markers", name: "Spectrum Aperture",
        x: [state.selectedPixel.x], y: [state.selectedPixel.y],
        marker: { symbol: "cross-thin", size: 16, color: "#34d399", line: { width: 2, color: "#34d399" } },
      });
    }

    const viewerEl = el("spherex-viewer");
    Plotly.react(viewerEl, traces, {
      paper_bgcolor: "rgba(0,0,0,0)",
      plot_bgcolor: "#020617",
      margin: { l: 42, r: 16, t: 10, b: 36 },
      uirevision: state.uiRevisionKey,
      xaxis: { title: "Pixel X (East Left)", color: "#94a3b8", gridcolor: "rgba(148,163,184,0.12)" },
      yaxis: { title: "Pixel Y (North Up)", color: "#94a3b8", scaleanchor: "x", gridcolor: "rgba(148,163,184,0.12)" },
      legend: { orientation: "h", y: 1.07, font: { color: "#cbd5e1", size: 10 } },
      shapes,
    }, { responsive: true, displaylogo: false });

    if (!state.viewerClickBound) {
      viewerEl.on("plotly_click", (evt) => {
        if (!evt.points || !evt.points.length) return;
        const px = Math.round(evt.points[0].x);
        const py = Math.round(evt.points[0].y);
        state.selectedPixel = { x: px, y: py };
        renderMainViewer();
        fetchAndPlotSpectrum(px, py);
      });
      state.viewerClickBound = true;
    }
  }

  async function fetchAndPlotSpectrum(x, y) {
    if (!state.exploreData) return;
    const info = state.exploreData.target_info;
    const params = new URLSearchParams({
      ra: info.ra_deg, dec: info.dec_deg, fov: info.fov_arcmin,
      x, y, aperture: 1, mode: el("data-mode-select").value,
    });
    const resp = await fetch(`/api/spectrum?${params.toString()}`);
    if (!resp.ok) return;
    state.spectrumData = await resp.json();
    renderSpectrumPlot();
  }

  function renderSpectrumPlot() {
    const spec = state.spectrumData;
    if (!spec) return;
    el("spectrum-coord-label").textContent = `Aperture pixel (${spec.pixel.x}, ${spec.pixel.y}) • Sky (${spec.pixel.ra_hms}, ${spec.pixel.dec_dms})`;

    const wavelengths = spec.wavelengths_um;
    const epochIds = Object.keys(spec.spectra);
    const activeEp =
      state.viewMode === "blink" && state.exploreData.epochs[state.frameIdx]
        ? state.exploreData.epochs[state.frameIdx].epoch_id
        : el("select-epoch-b").value || epochIds[epochIds.length - 1];

    const primaryEp = spec.spectra[activeEp] || spec.spectra[epochIds[0]];
    const traces = [{
      type: "scatter", mode: "lines+markers", name: `${activeEp} (${primaryEp.date_obs})`,
      x: wavelengths, y: primaryEp.flux,
      error_y: { type: "data", array: primaryEp.flux_err, visible: true, thickness: 1, color: "rgba(34,211,238,0.45)" },
      line: { color: "#22d3ee", width: 2.2 }, marker: { size: 4, color: "#22d3ee" },
    }];

    if (el("chk-compare-epochs").checked) {
      const refId = el("select-epoch-a").value || "DR1";
      if (refId !== activeEp && spec.spectra[refId]) {
        const refEp = spec.spectra[refId];
        traces.push({
          type: "scatter", mode: "lines", name: `${refId} (${refEp.date_obs})`,
          x: wavelengths, y: refEp.flux, line: { color: "#fb923c", width: 1.8, dash: "dash" },
        });
      }
    }

    const shapes = ARRAY_BAND_SHADES.map((b) => ({
      type: "rect", xref: "x", yref: "paper", x0: b.x0, x1: b.x1, y0: 0, y1: 1, fillcolor: b.color, line: { width: 0 },
    }));
    const annotations = ARRAY_BAND_SHADES.map((b) => ({
      x: (b.x0 + b.x1) / 2, y: 1.03, xref: "x", yref: "paper", text: b.label, showarrow: false, font: { size: 9, color: "#94a3b8" },
    }));

    if (el("chk-mol-bands").checked) {
      MOLECULAR_BANDS.forEach((m) => {
        shapes.push({ type: "line", xref: "x", yref: "paper", x0: m.x, x1: m.x, y0: 0, y1: 0.94, line: { color: m.color, width: 1, dash: "dot" } });
        annotations.push({ x: m.x, y: 0.95, xref: "x", yref: "paper", text: m.label, showarrow: false, font: { size: 9, color: m.color } });
      });
    }

    Plotly.react(el("spectrum-plot"), traces, {
      paper_bgcolor: "rgba(0,0,0,0)", plot_bgcolor: "#020617", margin: { l: 50, r: 16, t: 24, b: 42 },
      xaxis: { title: "Wavelength (microns)", range: [0.72, 5.05], color: "#94a3b8", gridcolor: "rgba(148,163,184,0.12)" },
      yaxis: { title: "Flux (MJy/sr)", color: "#94a3b8", gridcolor: "rgba(148,163,184,0.12)" },
      legend: { orientation: "h", y: -0.22, font: { color: "#cbd5e1", size: 10 } },
      shapes, annotations,
    }, { responsive: true, displaylogo: false });
  }

  function renderMetadataAndLogs() {
    const data = state.exploreData;
    if (!data) return;

    el("metadata-flags-container").innerHTML = data.epochs.map((ep) => {
      const fs = ep.flags_summary;
      const badges = Object.entries(fs.flag_counts)
        .map(([k, v]) => `<span class="px-1.5 py-0.5 rounded bg-rose-500/20 text-rose-300 border border-rose-500/30">${k}: ${v}px</span>`)
        .join(" ");
      return `<div class="p-2 rounded bg-slate-950/80 border border-slate-800">
        <div class="flex justify-between font-semibold text-slate-200">
          <span>${ep.epoch_id} (${ep.collection})</span>
          <span class="text-cyan-300 font-mono">MJD ${ep.mjd.toFixed(1)} • Zodi ${fs.zodi_mean_mjy_sr} MJy/sr</span>
        </div>
        <div class="text-[11px] text-slate-400 mt-0.5">Flagged: ${fs.flagged_percent}% (${fs.flagged_pixels}/${fs.total_pixels} px)</div>
        <div class="flex flex-wrap gap-1 mt-1">${badges || '<span class="text-emerald-400">Clean frame</span>'}</div>
      </div>`;
    }).join("");

    el("irsa-logs-container").innerHTML = data.irsa_logs.map((l) =>
      `<div class="p-1.5 rounded bg-slate-950/70 border border-slate-800/80">
        <span class="text-cyan-300">[${l.epoch_id}]</span> ${l.collection} &rarr; <b>${l.status}</b> (rows: ${l.rows_found}, files: ${l.files_downloaded})
      </div>`
    ).join("");

    const allCats = [
      ...data.catalogs.gaia.slice(0, 5).map((s) => ({ src: "Gaia DR3", ...s })),
      ...data.catalogs.wise.slice(0, 5).map((s) => ({ src: "AllWISE", ...s })),
    ];
    el("catalog-table-container").innerHTML = allCats.map((c) =>
      `<div class="flex justify-between py-1 border-b border-slate-800/60">
        <span class="truncate pr-2">${c.src}: <b>${c.id}</b></span>
        <span class="font-mono text-slate-400 whitespace-nowrap">${c.color_label} | PM (${c.pmra}, ${c.pmdec})</span>
      </div>`
    ).join("");
  }

  function startBlinkTimer() {
    stopBlinkTimer();
    const intervalMs = Math.max(125, Math.round(1000 / state.fps));
    state.blinkTimer = setInterval(() => {
      if (!state.exploreData || state.viewMode !== "blink") return;
      state.frameIdx = (state.frameIdx + 1) % state.exploreData.epochs.length;
      renderMainViewer();
      if (state.spectrumData && el("chk-compare-epochs").checked) renderSpectrumPlot();
    }, intervalMs);
  }

  function stopBlinkTimer() {
    if (state.blinkTimer) {
      clearInterval(state.blinkTimer);
      state.blinkTimer = null;
    }
  }

  function setViewMode(mode) {
    state.viewMode = mode;
    document.querySelectorAll(".viewmode-btn").forEach((b) => {
      const active = b.dataset.viewmode === mode;
      b.className = `viewmode-btn px-2 py-1.5 text-xs font-semibold rounded ${active ? "bg-cyan-600 text-white" : "bg-slate-800 text-slate-300"}`;
    });
    el("blink-controls").classList.toggle("hidden", mode !== "blink");
    el("subtract-controls").classList.toggle("hidden", mode !== "subtract");
    if (mode === "blink" && state.isPlaying) startBlinkTimer();
    else stopBlinkTimer();
    if (state.exploreData) {
      window.history.replaceState({}, "", buildUrlWithParams(state.exploreData));
      renderMainViewer();
    }
  }

  function bindEvents() {
    el("btn-search-query").addEventListener("click", () => {
      const q = el("input-query").value.trim();
      if (q) runExplore({ query: q });
    });
    el("input-query").addEventListener("keydown", (e) => {
      if (e.key === "Enter") {
        const q = el("input-query").value.trim();
        if (q) runExplore({ query: q });
      }
    });
    el("btn-load-coords").addEventListener("click", () => runExplore());
    ["select-fov", "select-array", "data-mode-select", "select-epoch-a", "select-epoch-b"].forEach((id) =>
      el(id).addEventListener("change", () => runExplore())
    );
    el("slider-alpha").addEventListener("input", (e) => (el("alpha-label").textContent = Number(e.target.value).toFixed(2)));
    el("slider-alpha").addEventListener("change", () => runExplore());

    document.querySelectorAll(".viewmode-btn").forEach((btn) =>
      btn.addEventListener("click", () => setViewMode(btn.dataset.viewmode))
    );

    el("btn-play-pause").addEventListener("click", () => {
      state.isPlaying = !state.isPlaying;
      el("btn-play-pause").textContent = state.isPlaying ? "Pause Blink" : "Play Blink";
      if (state.isPlaying && state.viewMode === "blink") startBlinkTimer();
      else stopBlinkTimer();
    });
    el("btn-prev-frame").addEventListener("click", () => {
      if (!state.exploreData) return;
      state.isPlaying = false; el("btn-play-pause").textContent = "Play Blink"; stopBlinkTimer();
      const n = state.exploreData.epochs.length;
      state.frameIdx = (state.frameIdx - 1 + n) % n;
      renderMainViewer();
    });
    el("btn-next-frame").addEventListener("click", () => {
      if (!state.exploreData) return;
      state.isPlaying = false; el("btn-play-pause").textContent = "Play Blink"; stopBlinkTimer();
      state.frameIdx = (state.frameIdx + 1) % state.exploreData.epochs.length;
      renderMainViewer();
    });
    el("slider-frame").addEventListener("input", (e) => {
      state.isPlaying = false; el("btn-play-pause").textContent = "Play Blink"; stopBlinkTimer();
      state.frameIdx = Number(e.target.value);
      renderMainViewer();
    });
    el("slider-fps").addEventListener("input", (e) => {
      state.fps = Number(e.target.value);
      el("fps-label").textContent = `${state.fps.toFixed(1)} FPS`;
      if (state.isPlaying && state.viewMode === "blink") startBlinkTimer();
    });

    ["chk-gaia", "chk-wise", "chk-flags", "select-stretch", "select-cmap"].forEach((id) =>
      el(id).addEventListener("change", () => { renderMainViewer(); syncAladinOverlays(); })
    );
    ["chk-compare-epochs", "chk-mol-bands"].forEach((id) =>
      el(id).addEventListener("change", () => renderSpectrumPlot())
    );

    el("btn-sync-from-aladin").addEventListener("click", () => {
      if (state.aladin) {
        const center = state.aladin.getRaDec();
        if (Array.isArray(center) && center.length === 2) {
          el("input-ra").value = center[0].toFixed(6);
          el("input-dec").value = center[1].toFixed(6);
          runExplore();
        }
      } else if (state.skyFallbackActive) {
        const gd = el("aladin-lite-div");
        if (gd && gd.layout && gd.layout.xaxis && gd.layout.yaxis) {
          const xr = gd.layout.xaxis.range;
          const yr = gd.layout.yaxis.range;
          const raCenter = (Number(xr[0]) + Number(xr[1])) * 0.5;
          const decCenter = (Number(yr[0]) + Number(yr[1])) * 0.5;
          if (Number.isFinite(raCenter) && Number.isFinite(decCenter)) {
            el("input-ra").value = raCenter.toFixed(6);
            el("input-dec").value = decCenter.toFixed(6);
            runExplore();
          }
        }
      }
    });

    el("btn-copy-url").addEventListener("click", async () => {
      if (!state.exploreData) return;
      await navigator.clipboard.writeText(buildUrlWithParams(state.exploreData));
      el("btn-copy-url").textContent = "Copied URL!";
      setTimeout(() => (el("btn-copy-url").textContent = "Copy Share URL"), 1800);
    });

    el("btn-copy-embed").addEventListener("click", async () => {
      if (!state.exploreData) return;
      const url = buildUrlWithParams(state.exploreData);
      await navigator.clipboard.writeText(`<iframe src="${url}" width="100%" height="820" style="border:0;border-radius:12px;" loading="lazy"></iframe>`);
      el("btn-copy-embed").textContent = "Copied <iframe>!";
      setTimeout(() => (el("btn-copy-embed").textContent = "Copy Embed <iframe>"), 1800);
    });

    el("btn-export-fits").addEventListener("click", () => {
      if (!state.exploreData) return;
      const info = state.exploreData.target_info;
      const ep = state.viewMode === "subtract" ? "DIFF" : (state.exploreData.epochs[state.frameIdx] || state.exploreData.epochs[0]).epoch_id;
      const params = new URLSearchParams({
        ra: info.ra_deg, dec: info.dec_deg, fov: info.fov_arcmin, epoch: ep,
        array: state.exploreData.array_info.selection, mode: el("data-mode-select").value,
        epoch_a: el("select-epoch-a").value || "DR1", epoch_b: el("select-epoch-b").value || "QR3",
        diff_alpha: el("slider-alpha").value,
      });
      window.open(`/api/export-fits?${params.toString()}`, "_blank");
    });

    el("btn-add-release").addEventListener("click", () => el("modal-release").classList.remove("hidden"));
    el("btn-close-modal").addEventListener("click", () => el("modal-release").classList.add("hidden"));
    el("btn-save-release").addEventListener("click", async () => {
      const payload = {
        epoch_id: el("new-ep-id").value.trim(),
        collection: el("new-ep-coll").value.trim(),
        label: el("new-ep-label").value.trim(),
        mjd: Number(el("new-ep-mjd").value),
        date_obs: el("new-ep-date").value.trim(),
      };
      const resp = await fetch("/api/collections", {
        method: "POST",
        headers: { "Content-Type": "application/json" },
        body: JSON.stringify(payload),
      });
      if (!resp.ok) { alert("Please fill out all data release fields."); return; }
      el("modal-release").classList.add("hidden");
      runExplore();
    });
  }

  async function bootstrap() {
    bindEvents();
    await loadTestTargets();

    const params = new URLSearchParams(window.location.search);
    const urlRa = params.get("ra");
    const urlDec = params.get("dec");
    const urlQuery = params.get("query") || params.get("target");
    const urlFov = params.get("fov");
    const urlArray = params.get("array");
    const urlView = params.get("view");
    const urlMode = params.get("mode");

    if (urlFov) {
      const formattedFov = Number(urlFov).toFixed(1);
      const sel = el("select-fov");
      const hasOpt = Array.from(sel.options).some((o) => o.value === formattedFov);
      sel.value = hasOpt ? formattedFov : "5.0";
    }
    if (urlArray) el("select-array").value = urlArray;
    if (urlMode) el("data-mode-select").value = urlMode;
    if (urlView && ["blink", "subtract", "coadd"].includes(urlView)) setViewMode(urlView);

    initAladin(Number(urlRa) || 133.795129, Number(urlDec) || -7.245147, Number(urlFov) || 5.0);

    if (urlQuery) {
      el("input-query").value = urlQuery;
      await runExplore({ query: urlQuery });
    } else if (urlRa && urlDec) {
      el("input-ra").value = urlRa;
      el("input-dec").value = urlDec;
      await runExplore();
    } else {
      el("input-query").value = "WISE 0855";
      await runExplore({ query: "WISE 0855" });
    }
  }

  window.addEventListener("DOMContentLoaded", bootstrap);
})();