#!/usr/bin/env python3
"""Generate the interactive Plotly + Animation GitHub Pages site (index.html) from results/."""
import json
import os
import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_HTML = os.path.join(ROOT, "index.html")


def load_data():
    with open(os.path.join(ROOT, "results", "task32_covariant_unimodular_action.json")) as f:
        t32 = json.load(f)
    with open(os.path.join(ROOT, "results", "task31_cobaya_planck_plik.json")) as f:
        t31 = json.load(f)
    with open(os.path.join(ROOT, "results", "task29_nbody_web.json")) as f:
        t29 = json.load(f)
    cmb = np.load(os.path.join(ROOT, "results", "task7_cmb_spectra.npz"))
    return t32, t31, t29, cmb


def build_payload(t32, t31, t29, cmb):
    ht = t32["ht_covariant_action"]
    z32 = [round(float(x), 4) for x in ht["z_grid"]]
    weff = [round(float(x), 4) for x in ht["w_eff_z"]]
    wcond = [round(float(x), 4) for x in ht["w_cond_two_phase"]]

    # Task 31 Cobaya scorecard
    m_order = ["PS_VD_CCBH_MD14", "NBody_ZeroLambda_Mmin", "w0waCDM", "Flat_LCDM"]
    m_labels = ["PS-VD-CCBH (MD14)", "N-Body HT Condensate (Lambda=0)", "w0waCDM (CPL)", "Flat LCDM"]
    dchi2 = [round(float(t31["models"][m]["delta_chi2_vs_LCDM"]), 2) for m in m_order]
    dbic = [round(float(t31["models"][m]["delta_BIC_vs_LCDM"]), 2) for m in m_order]
    s8_vals = [round(float(t31["models"][m]["S8"]), 4) for m in m_order]

    # Task 7 CMB TT (downsample smoothly for fast browser rendering)
    ell = cmb["ell"]
    step = 4
    ell_s = [int(x) for x in ell[::step]]
    tt_lcdm = [round(float(x), 2) for x in cmb["TT_lcdm"][::step]]
    tt_ts = [round(float(x), 2) for x in cmb["TT_fv737_freeH0"][::step]]

    # Task 29 N-body S_web(z) at z_dis = 3.2 (index 3)
    z29 = [round(float(s["z"]), 3) for s in t29["snapshots"]]
    s128 = [round(float(s["S_m128"][3]), 4) for s in t29["snapshots"]]
    shom = [round(float(s["S_hom"][3]), 4) for s in t29["snapshots"]]
    fof_14 = [round(float(x), 4) for x in t29["fvir_nbody_FoF"]["14"]]
    st_14 = [round(float(x), 4) for x in t29["fvir_sheth_tormen"]["14"]]

    return {
        "t32": {"z": z32, "w_eff": weff, "w_cond": wcond},
        "t31": {"labels": m_labels, "dchi2": dchi2, "dbic": dbic, "s8": s8_vals},
        "t7": {"ell": ell_s, "tt_lcdm": tt_lcdm, "tt_ts": tt_ts},
        "t29": {"z": z29, "s128": s128, "shom": shom, "fof_14": fof_14, "st_14": st_14},
    }


HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>Unimodular Cosmic-Web Cosmology — Interactive Explorer</title>
  <script src="https://cdn.plot.ly/plotly-2.35.2.min.js"></script>
  <style>
    :root {
      --bg: #060913;
      --panel: #0e1424;
      --border: #1e293b;
      --text: #e2e8f0;
      --muted: #94a3b8;
      --cyan: #38bdf8;
      --gold: #fbbf24;
      --emerald: #34d399;
      --rose: #fb7185;
    }
    * { box-sizing: border-box; }
    body {
      margin: 0;
      font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Inter, sans-serif;
      background: var(--bg);
      color: var(--text);
      line-height: 1.6;
    }
    a { color: var(--cyan); text-decoration: none; }
    a:hover { text-decoration: underline; }
    .container { max-width: 1220px; margin: 0 auto; padding: 2rem 1.25rem 4rem; }
    header {
      border-bottom: 1px solid var(--border);
      padding-bottom: 1.75rem;
      margin-bottom: 2rem;
    }
    .badge {
      display: inline-block;
      padding: 0.25rem 0.65rem;
      border-radius: 999px;
      font-size: 0.78rem;
      font-weight: 600;
      letter-spacing: 0.04em;
      background: rgba(56, 189, 248, 0.14);
      color: var(--cyan);
      border: 1px solid rgba(56, 189, 248, 0.3);
      margin-bottom: 0.75rem;
    }
    h1 { font-size: clamp(1.75rem, 3.2vw, 2.6rem); margin: 0 0 0.6rem; line-height: 1.2; }
    .subtitle { color: var(--muted); max-width: 850px; font-size: 1.05rem; margin: 0 0 1.25rem; }
    .links { display: flex; flex-wrap: wrap; gap: 0.75rem; }
    .btn {
      display: inline-block;
      padding: 0.5rem 0.95rem;
      border-radius: 8px;
      background: var(--panel);
      border: 1px solid var(--border);
      color: var(--text);
      font-size: 0.9rem;
      font-weight: 500;
    }
    .btn:hover { border-color: var(--cyan); text-decoration: none; }
    .kpis {
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(220px, 1fr));
      gap: 1rem;
      margin-bottom: 2.5rem;
    }
    .kpi {
      background: var(--panel);
      border: 1px solid var(--border);
      border-radius: 12px;
      padding: 1.1rem 1.2rem;
    }
    .kpi .val { font-size: 1.65rem; font-weight: 700; color: var(--gold); }
    .kpi .lbl { font-size: 0.85rem; color: var(--muted); margin-top: 0.2rem; }
    h2 { font-size: 1.45rem; margin: 2.4rem 0 0.9rem; border-left: 3px solid var(--cyan); padding-left: 0.75rem; }
    .grid-2 {
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(460px, 1fr));
      gap: 1.25rem;
    }
    .grid-3 {
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(340px, 1fr));
      gap: 1.25rem;
    }
    .card {
      background: var(--panel);
      border: 1px solid var(--border);
      border-radius: 12px;
      padding: 1rem;
      overflow: hidden;
    }
    .card h3 { margin: 0 0 0.35rem; font-size: 1.05rem; color: #f8fafc; }
    .card p { margin: 0 0 0.75rem; font-size: 0.88rem; color: var(--muted); }
    video {
      width: 100%;
      border-radius: 8px;
      border: 1px solid var(--border);
      background: #000;
    }
    .plot { width: 100%; height: 390px; }
    code {
      background: #131c31;
      padding: 0.15rem 0.4rem;
      border-radius: 5px;
      font-size: 0.88em;
      color: var(--cyan);
    }
    pre {
      background: #0b1020;
      border: 1px solid var(--border);
      border-radius: 10px;
      padding: 1rem;
      overflow-x: auto;
      font-size: 0.88rem;
      color: #cbd5e1;
    }
    footer {
      margin-top: 3rem;
      padding-top: 1.5rem;
      border-top: 1px solid var(--border);
      color: var(--muted);
      font-size: 0.88rem;
    }
    @media (max-width: 560px) {
      .grid-2, .grid-3 { grid-template-columns: 1fr; }
    }
  </style>
</head>
<body>
  <div class="container">
    <header>
      <div class="badge">32-TASK COSMOLOGY AUDIT &bull; &Lambda;<sub>bare</sub> = 0</div>
      <h1>Unimodular Cosmic-Web Cosmology</h1>
      <p class="subtitle">
        Can late-time cosmic acceleration emerge <strong>without a cosmological constant (&Lambda; = 0)</strong>
        from the growth of cosmic-web structure? Explore the 3D N-body animations and interactive Planck 2018,
        DESI DR2, Pantheon+, Union3, and DES-SN5YR results directly below.
      </p>
      <div class="links">
        <a class="btn" href="https://github.com/subsubl/unimodular-cosmic-web-cosmology">GitHub Repository</a>
        <a class="btn" href="docs/adiabatic_timescape_compendium.pdf">Master Compendium (PDF)</a>
        <a class="btn" href="paper/main.tex">LaTeX Manuscript</a>
        <a class="btn" href="formal/README.md">12 Lean 4 Proofs (0 sorry)</a>
      </div>
    </header>

    <section class="kpis">
      <div class="kpi">
        <div class="val" style="color: var(--emerald);">&Delta;BIC = &minus;3.39 / &minus;0.91</div>
        <div class="lbl">Official Cobaya Planck 2018 + DESI DR2 + DES-SN5YR (vs. w<sub>0</sub>w<sub>a</sub>CDM +4.86)</div>
      </div>
      <div class="kpi">
        <div class="val" style="color: var(--cyan);">128<sup>3</sup> PM N-Body</div>
        <div class="lbl">CAMB-initialized 256 Mpc/h box: ~10% cosmic-web halo quenching</div>
      </div>
      <div class="kpi">
        <div class="val" style="color: var(--rose);">12.1&sigma; &amp; 2,616 &chi;<sup>2</sup></div>
        <div class="lbl">Disproved: Two-Domain Timescape, point lenses &ge;10<sup>&minus;3</sup> M<sub>&odot;</sub>, scalar P(X,&phi;) &amp; G<sub>3</sub></div>
      </div>
      <div class="kpi">
        <div class="val">12 Lean 4 Modules</div>
        <div class="lbl">Machine-checked theorems in Lean 4 + Mathlib (0 sorrys)</div>
      </div>
    </section>

    <h2>1. Animations &amp; 3D Cosmic-Web Flythrough</h2>
    <div class="grid-3">
      <div class="card">
        <h3>3D Rotating Cosmic-Web Flythrough</h3>
        <p>128<sup>3</sup>/64<sup>3</sup> CAMB-initialized tracers in a 256 Mpc/h box (z = 4.5 &rarr; 0): diffuse filaments vs. gold virialized halos.</p>
        <video controls autoplay loop muted playsinline preload="metadata" poster="results/figures/poster_anim3_flythrough.jpg">
          <source src="results/figures/anim3_3d_cosmic_web_flythrough.mp4" type="video/mp4" />
        </video>
      </div>
      <div class="card">
        <h3>Cosmic Web &amp; Emergent w<sub>eff</sub>(z)</h3>
        <p>Synchronized 2D slab evolution alongside w<sub>eff</sub>(z), web screening &langle;S<sub>web</sub>&rangle;, and collapsed fraction f<sub>vir</sub>(z).</p>
        <video controls autoplay loop muted playsinline preload="metadata" poster="results/figures/poster_anim1_web_weff.jpg">
          <source src="results/figures/anim1_cosmic_web_and_weff.mp4" type="video/mp4" />
        </video>
      </div>
      <div class="card">
        <h3>32-Task 6-Probe Gauntlet</h3>
        <p>Watch rival &Lambda; = 0 and scalar-field models fail the 6-probe gauntlet while the HT Unimodular Condensate survives.</p>
        <video controls autoplay loop muted playsinline preload="metadata" poster="results/figures/poster_anim2_gauntlet.jpg">
          <source src="results/figures/anim2_32task_probe_gauntlet.mp4" type="video/mp4" />
        </video>
      </div>
    </div>

    <h2>2. Interactive Data Explorer (Plotly)</h2>
    <div class="grid-2">
      <div class="card">
        <h3>Ghost-Free Phantom Crossing &amp; Thawing (Task 32)</h3>
        <p>Henneaux&ndash;Teitelboim &theta;<sub>+</sub>-screened condensate (&Lambda;<sub>bare</sub> = 0) crosses w<sub>eff</sub> &lt; &minus;1 at high z and thaws to &minus;0.909 today.</p>
        <div id="plot-weff" class="plot"></div>
      </div>
      <div class="card">
        <h3>Official Cobaya Planck 2018 + DESI + DES5YR (Task 31)</h3>
        <p>Both &Lambda; = 0 survivors beat Flat &Lambda;CDM and w<sub>0</sub>w<sub>a</sub>CDM on &Delta;BIC across 2,547 effective data points.</p>
        <div id="plot-cobaya" class="plot"></div>
      </div>
      <div class="card">
        <h3>Why Two-Domain Timescape Fails Planck CMB (Task 7)</h3>
        <p>CAMB 2.0.5 TT spectrum: Timescape&rsquo;s 32% lower effective matter density distorts the acoustic peak-height ratios.</p>
        <div id="plot-cmb" class="plot"></div>
      </div>
      <div class="card">
        <h3>128<sup>3</sup> PM N-Body Screening &amp; Halo Growth (Task 29)</h3>
        <p>Real nonlinear PM N-body quenching (~10% at z = 0) and FoF halo fraction vs. Sheth&ndash;Tormen.</p>
        <div id="plot-nbody" class="plot"></div>
      </div>
    </div>

    <h2>3. Local 3D Interactive PyVista Viewer</h2>
    <div class="card">
      <p>Inspect the exported 128<sup>3</sup> cosmic-web VTK grid (<code>results/task29_nbody_128.vti</code>) and 40,609 2MRS galaxies interactively on your machine:</p>
      <pre>.venv/bin/python src/pyvista_3d_viewer.py              # side-by-side 3D N-body web + 2MRS galaxies
.venv/bin/python src/pyvista_3d_viewer.py --mode nbody # 128^3 CAMB cosmic web only
.venv/bin/python src/pyvista_3d_viewer.py --mode 2mrs  # 40,609 2MRS galaxies + displacement flow</pre>
    </div>

    <footer>
      Author: Matic &Scaron;ubelj &bull; Source code: MIT License &bull; Figures &amp; text: CC-BY-4.0 &bull;
      Generated directly from <code>results/task*.json</code> &amp; <code>results/task7_cmb_spectra.npz</code>.
    </footer>
  </div>

  <script>
    const DATA = __PAYLOAD__;
    const darkLayout = {
      paper_bgcolor: 'rgba(0,0,0,0)',
      plot_bgcolor: '#0b1020',
      font: { color: '#cbd5e1', size: 12 },
      margin: { l: 55, r: 20, t: 20, b: 48 },
      xaxis: { gridcolor: '#1e293b', zerolinecolor: '#334155' },
      yaxis: { gridcolor: '#1e293b', zerolinecolor: '#334155' },
      legend: { orientation: 'h', y: -0.22, x: 0 }
    };

    // 1. w_eff(z)
    Plotly.newPlot('plot-weff', [
      { x: DATA.t32.z, y: DATA.t32.w_eff, name: 'Emergent w_eff(z)', line: { color: '#38bdf8', width: 3 } },
      { x: DATA.t32.z, y: DATA.t32.w_cond, name: 'Condensate w_cond(z) >= -1', line: { color: '#fbbf24', width: 2, dash: 'dot' } },
      { x: [0, 3], y: [-1, -1], name: 'LCDM (w = -1)', line: { color: '#94a3b8', width: 1.5, dash: 'dash' } }
    ], {
      ...darkLayout,
      xaxis: { ...darkLayout.xaxis, title: 'Redshift z' },
      yaxis: { ...darkLayout.yaxis, title: 'Equation of state w(z)', range: [-1.22, -0.82] }
    }, { responsive: true });

    // 2. Cobaya Task 31
    Plotly.newPlot('plot-cobaya', [
      { x: DATA.t31.labels, y: DATA.t31.dchi2, name: 'Delta chi^2', type: 'bar', marker: { color: '#38bdf8' } },
      { x: DATA.t31.labels, y: DATA.t31.dbic, name: 'Delta BIC', type: 'bar', marker: { color: '#fbbf24' } }
    ], {
      ...darkLayout,
      barmode: 'group',
      yaxis: { ...darkLayout.yaxis, title: 'Delta vs. Flat LCDM (lower is better)' }
    }, { responsive: true });

    // 3. CMB TT
    Plotly.newPlot('plot-cmb', [
      { x: DATA.t7.ell, y: DATA.t7.tt_lcdm, name: 'Flat LCDM (Planck fit)', line: { color: '#34d399', width: 2.5 } },
      { x: DATA.t7.ell, y: DATA.t7.tt_ts, name: 'Two-Domain Timescape (fv=0.737)', line: { color: '#fb7185', width: 2 } }
    ], {
      ...darkLayout,
      xaxis: { ...darkLayout.xaxis, title: 'Multipole ell', type: 'log' },
      yaxis: { ...darkLayout.yaxis, title: 'D_ell^TT [uK^2]' }
    }, { responsive: true });

    // 4. N-body screening
    Plotly.newPlot('plot-nbody', [
      { x: DATA.t29.z, y: DATA.t29.shom, name: 'Homogeneous S_hom(z)', line: { color: '#94a3b8', width: 2, dash: 'dash' } },
      { x: DATA.t29.z, y: DATA.t29.s128, name: 'N-Body Web S_web(z)', line: { color: '#38bdf8', width: 3 } }
    ], {
      ...darkLayout,
      xaxis: { ...darkLayout.xaxis, title: 'Redshift z', autorange: 'reversed' },
      yaxis: { ...darkLayout.yaxis, title: 'Screening factor S(z)' }
    }, { responsive: true });
  </script>
</body>
</html>
"""


def main():
    t32, t31, t29, cmb = load_data()
    payload = build_payload(t32, t31, t29, cmb)
    html = HTML_TEMPLATE.replace("__PAYLOAD__", json.dumps(payload))
    with open(OUT_HTML, "w", encoding="utf-8") as f:
        f.write(html)
    nojekyll = os.path.join(ROOT, ".nojekyll")
    if not os.path.exists(nojekyll):
        open(nojekyll, "w").close()
    print(f"Saved {OUT_HTML} ({os.path.getsize(OUT_HTML) / 1024:.1f} KB)")


if __name__ == "__main__":
    main()
