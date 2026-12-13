import csv
import json
import math
import os

CSV_FILE = "geometrias_12_modelos.csv"
PANTHEON_FILE = "Pantheon+SH0ES.dat"
HTML_FILE = "panel_universo.html"

C_KMS = 299792.458
H0_REF = 73.04
T_HUBBLE_GYR = (3.085677581e19 / H0_REF) / 3.15576e16

MODEL_META = {
    "Plano_Nuestro":       {"k": 0,  "ok": 0.0,  "geo": "Plana (k = 0)",    "params": "Ωm=0.30 · ΩΛ=0.70", "desc": "Ωr=0, Ωm=0.30, ΩΛ=0.70 — Expansión acelerada (ΛCDM)"},
    "Plano_Solo_Rad":      {"k": 0,  "ok": 0.0,  "geo": "Plana (k = 0)",    "params": "Ωr=1.00",           "desc": "Ωr=1.0, Ωm=0, ΩΛ=0 — Expansión frenada a(t) ∝ t^(1/2)"},
    "Plano_Solo_Mat":      {"k": 0,  "ok": 0.0,  "geo": "Plana (k = 0)",    "params": "Ωm=1.00",           "desc": "Ωr=0, Ωm=1.0, ΩΛ=0 — Einstein–de Sitter a(t) ∝ t^(2/3)"},
    "Plano_Solo_Lambda":   {"k": 0,  "ok": 0.0,  "geo": "Plana (k = 0)",    "params": "ΩΛ=1.00",           "desc": "Ωr=0, Ωm=0, ΩΛ=1.0 — De Sitter exponencial a(t) ∝ e^(H₀t)"},
    "Cerrado_Nuestro":     {"k": 1,  "ok": -1.0, "geo": "Cerrada (k = +1)", "params": "Ωm=0.60 · ΩΛ=1.40", "desc": "Ωr=0, Ωm=0.60, ΩΛ=1.40 — Λ domina sobre la curvatura"},
    "Cerrado_Solo_Rad":    {"k": 1,  "ok": -1.0, "geo": "Cerrada (k = +1)", "params": "Ωr=2.00",           "desc": "Ωr=2.0, Ωm=0, ΩΛ=0 — Máximo en a=√2 y Big Crunch"},
    "Cerrado_Solo_Mat":    {"k": 1,  "ok": -1.0, "geo": "Cerrada (k = +1)", "params": "Ωm=2.00",           "desc": "Ωr=0, Ωm=2.0, ΩΛ=0 — Cicloide exacta: a_max=2 y Big Crunch"},
    "Cerrado_Solo_Lambda": {"k": 1,  "ok": -1.0, "geo": "Cerrada (k = +1)", "params": "ΩΛ=2.00",           "desc": "Ωr=0, Ωm=0, ΩΛ=2.0 — Rebote desde a_min ≈ 0.707"},
    "Abierto_Nuestro":     {"k": -1, "ok": 0.5,  "geo": "Abierta (k = -1)", "params": "Ωm=0.15 · ΩΛ=0.35", "desc": "Ωr=0, Ωm=0.15, ΩΛ=0.35 — Expansión eterna acelerada"},
    "Abierto_Solo_Rad":    {"k": -1, "ok": 0.5,  "geo": "Abierta (k = -1)", "params": "Ωr=0.50",           "desc": "Ωr=0.5, Ωm=0, ΩΛ=0 — Expansión eterna dominada por curvatura"},
    "Abierto_Solo_Mat":    {"k": -1, "ok": 0.5,  "geo": "Abierta (k = -1)", "params": "Ωm=0.50",           "desc": "Ωr=0, Ωm=0.50, ΩΛ=0 — Expansión eterna hacia ritmo lineal"},
    "Abierto_Solo_Lambda": {"k": -1, "ok": 0.5,  "geo": "Abierta (k = -1)", "params": "ΩΛ=0.50",           "desc": "Ωr=0, Ωm=0, ΩΛ=0.50 — Expansión exponencial hiperbólica"},
}


def load_pantheon(path):
    if not os.path.exists(path):
        return None
    rows = []
    with open(path, "r", encoding="utf-8") as f:
        header = None
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            if header is None:
                header = parts
                idx_z = header.index("zHD")
                idx_mu = header.index("MU_SH0ES")
                idx_err = header.index("MU_SH0ES_ERR_DIAG")
                continue
            z = float(parts[idx_z])
            mu = float(parts[idx_mu])
            err = float(parts[idx_err])
            if z > 0.01:
                rows.append((z, mu, err))
    if not rows:
        return None
    rows.sort(key=lambda r: r[0])
    return {
        "z": [round(r[0], 5) for r in rows],
        "mu": [round(r[1], 4) for r in rows],
        "err": [round(r[2], 4) for r in rows],
    }


def mu_analytic(z_list, H0, Om, OL):
    Ok = 1.0 - Om - OL
    RH = C_KMS / H0
    out = []
    for z in z_list:
        n_steps = 80
        dz = z / n_steps
        chi = 0.0
        for i in range(n_steps):
            z1 = i * dz
            z2 = (i + 1) * dz
            zm = 0.5 * (z1 + z2)

            def inv_e(zp):
                e2 = Om * (1.0 + zp) ** 3 + Ok * (1.0 + zp) ** 2 + OL
                return 1.0 / math.sqrt(max(e2, 1e-12))

            chi += (dz / 6.0) * (inv_e(z1) + 4.0 * inv_e(zm) + inv_e(z2))

        if abs(Ok) < 1e-6:
            dM = RH * chi
        elif Ok < 0:
            sq = math.sqrt(abs(Ok))
            dM = (RH / sq) * math.sin(sq * chi)
        else:
            sq = math.sqrt(Ok)
            dM = (RH / sq) * math.sinh(sq * chi)

        dL = (1.0 + z) * dM
        out.append(5.0 * math.log10(max(dL, 1e-10)) + 25.0)
    return out


def fit_supernovae(sn):
    if not sn:
        return None
    z_arr, mu_arr, err_arr = sn["z"], sn["mu"], sn["err"]
    best = (1e18, 73.0, 0.30, 0.70)
    w_sum = sum(1.0 / (e * e) for e in err_arr)
    for Om in [i * 0.05 for i in range(0, 21)]:
        for OL in [i * 0.05 for i in range(0, 25)]:
            mu_base = mu_analytic(z_arr, 70.0, Om, OL)
            dm = sum((m - mb) / (e * e) for m, mb, e in zip(mu_arr, mu_base, err_arr)) / w_sum
            chi2 = sum(((m - (mb + dm)) / e) ** 2 for m, mb, e in zip(mu_arr, mu_base, err_arr))
            if chi2 < best[0]:
                H0_opt = 70.0 * (10.0 ** (-dm / 5.0))
                best = (chi2, H0_opt, Om, OL)
    _, H0_f, Om_f, OL_f = best
    mu_fit = mu_analytic(z_arr, H0_f, Om_f, OL_f)
    chi2 = sum(((m - mf) / e) ** 2 for m, mf, e in zip(mu_arr, mu_fit, err_arr))
    z_grid = [round(0.01 + i * (max(z_arr) - 0.01) / 140.0, 5) for i in range(141)]
    mu_grid = [round(v, 4) for v in mu_analytic(z_grid, H0_f, Om_f, OL_f)]
    return {
        "H0": round(H0_f, 2),
        "Om": round(Om_f, 3),
        "OL": round(OL_f, 3),
        "chi2": round(chi2, 1),
        "dof": len(z_arr) - 3,
        "z_grid": z_grid,
        "mu_grid": mu_grid,
    }


def load_models(csv_path, sn):
    if not os.path.exists(csv_path):
        raise FileNotFoundError(f"No se encontró '{csv_path}'. Ejecuta primero la simulación en C++.")

    raw = {}
    with open(csv_path, "r", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        has_v = "v" in fields
        has_h = "H" in fields
        for row in reader:
            name = row["modelo"].strip()
            t_val = float(row["t"])
            a_val = float(row["a"])
            v_val = float(row["v"]) if has_v else None
            h_val = float(row["H"]) if has_h else None
            raw.setdefault(name, []).append((t_val, a_val, v_val, h_val))

    models = {}
    for name, pts in raw.items():
        if not pts:
            continue
        meta = MODEL_META.get(name, {"k": 0, "ok": 0.0, "geo": "Desconocida", "params": "", "desc": name})

        exp_pts = [p for p in pts if (p[2] is None or p[2] > 0) and p[1] > 0]
        t0_adim, t0_gyr, chi2_sn = None, None, None
        z_curve, mu_curve = [], []

        if exp_pts and exp_pts[0][1] <= 1.0 <= exp_pts[-1][1]:
            for i in range(len(exp_pts) - 1):
                a1, a2 = exp_pts[i][1], exp_pts[i + 1][1]
                if a1 <= 1.0 <= a2:
                    t1, t2 = exp_pts[i][0], exp_pts[i + 1][0]
                    frac = (1.0 - a1) / (a2 - a1) if a2 > a1 else 0.0
                    t0_adim = t1 + frac * (t2 - t1)
                    t0_gyr = t0_adim * T_HUBBLE_GYR
                    break

            if sn and t0_adim is not None:
                past = [p for p in exp_pts if p[0] < t0_adim] + [(t0_adim, 1.0, 0.0, 0.0)]
                chi_acc = 0.0
                RH = C_KMS / H0_REF
                ok = meta["ok"]
                z_raw, mu_raw = [], []

                for i in range(len(past) - 1, 0, -1):
                    t_hi, a_hi = past[i][0], past[i][1]
                    t_lo, a_lo = past[i - 1][0], past[i - 1][1]
                    chi_acc += 0.5 * (t_hi - t_lo) * (1.0 / a_hi + 1.0 / a_lo)
                    z_val = (1.0 / a_lo) - 1.0
                    if 0.008 <= z_val <= 2.5:
                        if abs(ok) < 1e-8:
                            dM = RH * chi_acc
                        elif ok < 0:
                            sq = math.sqrt(abs(ok))
                            dM = (RH / sq) * math.sin(sq * chi_acc)
                        else:
                            sq = math.sqrt(ok)
                            dM = (RH / sq) * math.sinh(sq * chi_acc)
                        dL = (1.0 + z_val) * dM
                        if dL > 0:
                            z_raw.append(z_val)
                            mu_raw.append(5.0 * math.log10(dL) + 25.0)

                if len(z_raw) > 5:
                    step_z = max(1, len(z_raw) // 160)
                    z_curve = [round(z_raw[i], 5) for i in range(0, len(z_raw), step_z)]
                    mu_curve = [round(mu_raw[i], 4) for i in range(0, len(mu_raw), step_z)]

                    c2, j = 0.0, 0
                    for zs, mus, errs in zip(sn["z"], sn["mu"], sn["err"]):
                        while j < len(z_raw) - 2 and z_raw[j + 1] < zs:
                            j += 1
                        if z_raw[j] <= zs <= z_raw[j + 1]:
                            f = (zs - z_raw[j]) / max(z_raw[j + 1] - z_raw[j], 1e-9)
                            mu_pred = mu_raw[j] + f * (mu_raw[j + 1] - mu_raw[j])
                            c2 += ((mus - mu_pred) / errs) ** 2
                    chi2_sn = round(c2, 1)

        max_pts = 1600
        if len(pts) > max_pts:
            peak_idx = max(range(len(pts)), key=lambda i: pts[i][1])
            step = (len(pts) - 1) / (max_pts - 1)
            indices = sorted(set([0, peak_idx, len(pts) - 1] + [int(round(i * step)) for i in range(max_pts)]))
            pts_sub = [pts[i] for i in indices]
        else:
            pts_sub = pts

        n = len(pts_sub)
        dadt_list = []
        for i in range(n):
            if pts_sub[i][2] is not None:
                v = pts_sub[i][2]
            elif n == 1:
                v = 0.0
            elif i == 0:
                dt = pts_sub[1][0] - pts_sub[0][0]
                v = (pts_sub[1][1] - pts_sub[0][1]) / dt if dt > 0 else 0.0
            elif i == n - 1:
                dt = pts_sub[-1][0] - pts_sub[-2][0]
                v = (pts_sub[-1][1] - pts_sub[-2][1]) / dt if dt > 0 else 0.0
            else:
                dt = pts_sub[i + 1][0] - pts_sub[i - 1][0]
                v = (pts_sub[i + 1][1] - pts_sub[i - 1][1]) / dt if dt > 0 else 0.0
            dadt_list.append(round(v, 6))

        models[name] = {
            "name": name,
            "k": meta["k"],
            "geo": meta["geo"],
            "params": meta["params"],
            "desc": meta["desc"],
            "t": [round(p[0], 6) for p in pts_sub],
            "a": [round(p[1], 6) for p in pts_sub],
            "dadt": dadt_list,
            "tMax": round(pts[-1][0], 6),
            "aMax": round(max(p[1] for p in pts), 6),
            "t0_gyr": round(t0_gyr, 2) if t0_gyr is not None else None,
            "chi2_sn": chi2_sn,
            "z_sn": z_curve,
            "mu_sn": mu_curve,
        }
    return models


HTML_TEMPLATE = r"""<!DOCTYPE html>
<html lang="es">
<head>
  <meta charset="UTF-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1.0" />
  <title>Simulador Cosmológico — 12 Modelos de Friedmann</title>
  <style>
    :root {
      --bg: #060913;
      --panel: #0d1324;
      --border: #1e2a4a;
      --text: #e6edf7;
      --muted: #8fa3c8;
      --accent: #4ea8ff;
      --accent2: #a855f7;
    }
    * { box-sizing: border-box; }
    body {
      margin: 0;
      padding: 16px;
      background: var(--bg);
      color: var(--text);
      font-family: system-ui, -apple-system, Segoe UI, Roboto, sans-serif;
    }
    .container { max-width: 1540px; margin: 0 auto; display: flex; flex-direction: column; gap: 14px; }
    header {
      display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 12px;
      background: var(--panel); border: 1px solid var(--border); border-radius: 12px; padding: 14px 18px;
    }
    header h1 { margin: 0; font-size: 1.15rem; font-weight: 700; }
    header p { margin: 3px 0 0; font-size: 0.85rem; color: var(--muted); }
    .fit-badge {
      background: rgba(16, 185, 129, 0.14);
      border: 1px solid rgba(16, 185, 129, 0.45);
      color: #6ee7b7;
      padding: 7px 12px;
      border-radius: 8px;
      font-size: 0.82rem;
      font-weight: 600;
    }
    .workspace {
      display: grid;
      grid-template-columns: 255px 1fr;
      gap: 14px;
      align-items: start;
    }
    .sidebar {
      background: var(--panel);
      border: 1px solid var(--border);
      border-radius: 12px;
      padding: 12px;
      display: flex;
      flex-direction: column;
      gap: 12px;
      position: sticky;
      top: 16px;
    }
    .sidebar-header {
      font-size: 0.78rem;
      font-weight: 700;
      text-transform: uppercase;
      letter-spacing: 0.06em;
      color: var(--muted);
      padding: 0 4px;
    }
    #modelList { display: flex; flex-direction: column; gap: 12px; }
    .model-group { display: flex; flex-direction: column; gap: 5px; }
    .model-group-list { display: flex; flex-direction: column; gap: 5px; }
    .group-title {
      font-size: 0.74rem;
      font-weight: 700;
      color: #7da6e8;
      text-transform: uppercase;
      letter-spacing: 0.04em;
      padding: 4px 6px 2px;
      border-bottom: 1px solid rgba(30, 42, 74, 0.9);
      margin-bottom: 2px;
    }
    .model-btn {
      width: 100%;
      text-align: left;
      background: #10182e;
      color: var(--text);
      border: 1px solid #1e2a4a;
      border-radius: 8px;
      padding: 7px 10px;
      cursor: pointer;
      display: flex;
      flex-direction: column;
      gap: 2px;
      transition: border-color 0.15s, background 0.15s;
    }
    .model-btn:hover { border-color: var(--accent); background: #142040; }
    .model-btn.active {
      background: linear-gradient(135deg, rgba(37, 99, 235, 0.28), rgba(124, 58, 237, 0.28));
      border-color: var(--accent);
      box-shadow: inset 3px 0 0 var(--accent);
    }
    .model-btn .m-name { font-size: 0.86rem; font-weight: 600; color: var(--text); }
    .model-btn .m-sub { font-size: 0.73rem; color: var(--muted); }
    .model-btn.active .m-sub { color: #c8daf8; }
    .main-content { display: flex; flex-direction: column; gap: 14px; min-width: 0; }
    .controls {
      display: flex; flex-wrap: wrap; align-items: center; gap: 10px;
      background: var(--panel); border: 1px solid var(--border); border-radius: 12px; padding: 12px 16px;
    }
    .controls label { font-size: 0.85rem; color: var(--muted); }
    select, button {
      background: #131c36; color: var(--text); border: 1px solid #2b3c6b;
      border-radius: 8px; padding: 8px 12px; font-size: 0.9rem; cursor: pointer;
    }
    select:hover, button:hover { border-color: var(--accent); }
    button.primary { background: linear-gradient(135deg, #2563eb, #7c3aed); border: none; font-weight: 600; }
    .model-desc { margin-left: auto; font-size: 0.85rem; color: #b7c8e8; }
    .metrics {
      display: grid; grid-template-columns: repeat(auto-fit, minmax(145px, 1fr)); gap: 10px;
    }
    .card {
      background: var(--panel); border: 1px solid var(--border); border-radius: 10px; padding: 10px 14px;
    }
    .card .label { font-size: 0.72rem; color: var(--muted); text-transform: uppercase; letter-spacing: 0.04em; }
    .card .val { font-size: 1.15rem; font-weight: 700; margin-top: 4px; font-variant-numeric: tabular-nums; }
    .grid {
      display: grid; grid-template-columns: 1fr 1fr; gap: 14px;
    }
    .canvas-box {
      background: var(--panel); border: 1px solid var(--border); border-radius: 12px; padding: 12px;
      display: flex; flex-direction: column; gap: 8px;
    }
    .canvas-box.full { grid-column: 1 / -1; }
    .canvas-title {
      display: flex; flex-wrap: wrap; justify-content: space-between; align-items: center; gap: 8px;
      font-size: 0.88rem; font-weight: 600; color: #cbd8ee;
    }
    .canvas-title .sub { font-size: 0.78rem; font-weight: 400; color: var(--muted); }
    canvas { width: 100%; height: 420px; border-radius: 8px; display: block; background: #040711; }
    #hubbleCanvas { height: 340px; }
    #plotCanvas { cursor: ew-resize; }
    @media (max-width: 1080px) {
      .workspace { grid-template-columns: 1fr; }
      .sidebar { position: static; }
      .model-group-list { display: grid; grid-template-columns: repeat(auto-fit, minmax(160px, 1fr)); gap: 6px; }
    }
    @media (max-width: 820px) {
      .grid { grid-template-columns: 1fr; }
      .model-desc { margin-left: 0; }
    }
  </style>
</head>
<body>
  <div class="container">
    <header>
      <div>
        <h1>Evolución Cosmológica — 12 Modelos de Friedmann</h1>
        <p>Simulación numérica RK4 de la expansión espacial comóvil, partículas de materia y supernovas Pantheon+</p>
      </div>
      <div id="fitBadge" class="fit-badge" style="display: none;"></div>
    </header>

    <div class="workspace">
      <aside class="sidebar">
        <div class="sidebar-header">Modelos Cosmológicos</div>
        <div id="modelList"></div>
      </aside>

      <main class="main-content">
        <div class="controls">
          <button id="playBtn" class="primary" type="button">Pausar</button>
          <button id="resetBtn" type="button">Reiniciar</button>
          <label for="speedSelect">Velocidad:</label>
          <select id="speedSelect">
            <option value="0.5">0.5x</option>
            <option value="1" selected>1x</option>
            <option value="2">2x</option>
            <option value="4">4x</option>
          </select>
          <div id="modelDesc" class="model-desc"></div>
        </div>

        <div class="metrics">
          <div class="card">
            <div class="label">Tiempo cósmico (t)</div>
            <div class="val" id="mTime">0.000</div>
          </div>
          <div class="card">
            <div class="label">Factor de escala a(t)</div>
            <div class="val" id="mScale">0.000</div>
          </div>
          <div class="card">
            <div class="label">Velocidad da/dt</div>
            <div class="val" id="mVel">0.000</div>
          </div>
          <div class="card">
            <div class="label">Parámetro Hubble H(t)</div>
            <div class="val" id="mHubble">0.000</div>
          </div>
          <div class="card">
            <div class="label">Edad Actual t₀ (a=1)</div>
            <div class="val" id="mAge">—</div>
          </div>
          <div class="card">
            <div class="label">χ² vs Pantheon+</div>
            <div class="val" id="mChi2">—</div>
          </div>
          <div class="card">
            <div class="label">Geometría / Fase</div>
            <div class="val" id="mPhase">—</div>
          </div>
        </div>

        <div class="grid">
          <div class="canvas-box">
            <div class="canvas-title">
              <span>Espacio Comóvil, Partículas y Galaxias</span>
              <span class="sub">Partículas + estelas de flujo de Hubble</span>
            </div>
            <canvas id="spaceCanvas"></canvas>
          </div>

          <div class="canvas-box">
            <div class="canvas-title">
              <span>Factor de Escala a(t) vs Tiempo t</span>
              <span class="sub">Haz clic o arrastra para mover t</span>
            </div>
            <canvas id="plotCanvas"></canvas>
          </div>

          <div class="canvas-box full" id="hubbleBox" style="display: none;">
            <div class="canvas-title">
              <span>Diagrama de Hubble: Módulo de Distancia μ(z) vs. Catálogo Pantheon+</span>
              <span class="sub">Gris: SNe Ia reales · Verde: Mejor ajuste · Azul: Modelo RK4 seleccionado</span>
            </div>
            <canvas id="hubbleCanvas"></canvas>
          </div>
        </div>
      </main>
    </div>
  </div>

  <script>
    const MODELS = MODELS_JSON;
    const SN_DATA = SN_JSON;
    const FIT_DATA = FIT_JSON;
    const MODEL_NAMES = Object.keys(MODELS);

    if (SN_DATA && FIT_DATA) {
      const badge = document.getElementById("fitBadge");
      badge.style.display = "block";
      badge.textContent = `Pantheon+ (N=${SN_DATA.z.length}): H₀=${FIT_DATA.H0} · Ωm=${FIT_DATA.Om} · ΩΛ=${FIT_DATA.OL} · χ²/dof=${FIT_DATA.chi2}/${FIT_DATA.dof}`;
      document.getElementById("hubbleBox").style.display = "flex";
    }

    const modelList = document.getElementById("modelList");
    const playBtn = document.getElementById("playBtn");
    const resetBtn = document.getElementById("resetBtn");
    const speedSelect = document.getElementById("speedSelect");
    const modelDesc = document.getElementById("modelDesc");
    const mTime = document.getElementById("mTime");
    const mScale = document.getElementById("mScale");
    const mVel = document.getElementById("mVel");
    const mHubble = document.getElementById("mHubble");
    const mAge = document.getElementById("mAge");
    const mChi2 = document.getElementById("mChi2");
    const mPhase = document.getElementById("mPhase");
    const spaceCanvas = document.getElementById("spaceCanvas");
    const plotCanvas = document.getElementById("plotCanvas");
    const hubbleCanvas = document.getElementById("hubbleCanvas");
    const sCtx = spaceCanvas.getContext("2d");
    const pCtx = plotCanvas.getContext("2d");
    const hCtx = hubbleCanvas.getContext("2d");

    let spaceDim = { w: 600, h: 420 };
    let plotDim = { w: 600, h: 420 };
    let hubbleDim = { w: 1200, h: 340 };

    const modelButtons = {};
    const groups = [
      { label: "Geometría Plana (k = 0)", filter: m => m.k === 0 },
      { label: "Geometría Cerrada (k = +1)", filter: m => m.k === 1 },
      { label: "Geometría Abierta (k = -1)", filter: m => m.k === -1 },
    ];

    for (const g of groups) {
      const namesInGroup = MODEL_NAMES.filter(n => g.filter(MODELS[n]));
      if (namesInGroup.length === 0) continue;

      const groupEl = document.createElement("div");
      groupEl.className = "model-group";

      const titleEl = document.createElement("div");
      titleEl.className = "group-title";
      titleEl.textContent = g.label;
      groupEl.appendChild(titleEl);

      const listEl = document.createElement("div");
      listEl.className = "model-group-list";

      for (const name of namesInGroup) {
        const m = MODELS[name];
        const btn = document.createElement("button");
        btn.type = "button";
        btn.className = "model-btn";
        btn.dataset.model = name;

        const nameSpan = document.createElement("span");
        nameSpan.className = "m-name";
        nameSpan.textContent = name.replace(/_/g, " ");

        const subSpan = document.createElement("span");
        subSpan.className = "m-sub";
        subSpan.textContent = m.params || m.geo;

        btn.appendChild(nameSpan);
        btn.appendChild(subSpan);
        btn.addEventListener("click", () => selectModel(name));
        listEl.appendChild(btn);
        modelButtons[name] = btn;
      }

      groupEl.appendChild(listEl);
      modelList.appendChild(groupEl);
    }

    let currentName = MODELS["Plano_Nuestro"] ? "Plano_Nuestro" : MODEL_NAMES[0];
    let currentGeo = MODELS[currentName];

    const maxAVal = Math.max(...MODEL_NAMES.map(n => MODELS[n].aMax));
    const A_MAX_CAP = 10.5;
    const A_MAX_PLOT = Math.min(A_MAX_CAP, Math.max(2.2, maxAVal * 1.05));

    // Generador determinista para galaxias y partículas de trazado cósmico
    let seed = 42;
    function rand() {
      seed = (seed * 1664525 + 1013904223) % 4294967296;
      return seed / 4294967296;
    }

    // 1. Galaxias principales
    const galaxies = [];
    for (let i = 0; i < 180; i++) {
      const isInner = i < 65;
      const maxR = isInner ? 1.05 : 2.8;
      const radDist = 0.08 + maxR * Math.pow(rand(), isInner ? 0.9 : 0.65);
      const theta = rand() * Math.PI * 2;
      galaxies.push({
        x: radDist * Math.cos(theta),
        y: radDist * Math.sin(theta),
        r: 1.5 + rand() * 2.1,
        spiral: rand() > 0.45,
        angle: rand() * Math.PI * 2
      });
    }

    // 2. Nube densa de 480 partículas de materia/polvo comóvil con estela radial
    const particles = [];
    for (let i = 0; i < 480; i++) {
      const tier = i % 3;
      const maxR = tier === 0 ? 0.85 : (tier === 1 ? 2.4 : 5.6);
      const minR = tier === 0 ? 0.025 : (tier === 1 ? 0.25 : 0.9);
      const radDist = minR + (maxR - minR) * Math.pow(rand(), 0.78);
      const theta = rand() * Math.PI * 2;
      particles.push({
        x: radDist * Math.cos(theta),
        y: radDist * Math.sin(theta),
        rDist: radDist,
        size: 0.8 + rand() * 1.35,
        alpha: 0.35 + rand() * 0.55,
        hueShift: (rand() - 0.5) * 30
      });
    }

    let simTime = 0;
    let playing = true;
    let speed = 1.0;

    function selectModel(name) {
      currentName = name;
      currentGeo = MODELS[name];
      modelDesc.textContent = `${currentGeo.geo} · ${currentGeo.desc}`;
      mAge.textContent = currentGeo.t0_gyr !== null ? `${currentGeo.t0_gyr} Gyr` : "No llega a a=1";
      mChi2.textContent = currentGeo.chi2_sn !== null ? `${currentGeo.chi2_sn}` : "N/A";
      simTime = 0;
      playing = true;
      playBtn.textContent = "Pausar";
      for (const [mName, btn] of Object.entries(modelButtons)) {
        btn.classList.toggle("active", mName === name);
      }
      if (SN_DATA && FIT_DATA) drawHubble();
    }

    playBtn.addEventListener("click", () => {
      if (!playing && simTime >= currentGeo.tMax - 1e-6) {
        simTime = 0;
      }
      playing = !playing;
      playBtn.textContent = playing ? "Pausar" : "Reanudar";
    });

    resetBtn.addEventListener("click", () => {
      simTime = 0;
      playing = true;
      playBtn.textContent = "Pausar";
    });

    speedSelect.addEventListener("change", e => {
      speed = parseFloat(e.target.value) || 1.0;
    });

    function resizeCanvases() {
      const dpr = window.devicePixelRatio || 1;
      const targets = [[spaceCanvas, spaceDim], [plotCanvas, plotDim]];
      if (SN_DATA && FIT_DATA) targets.push([hubbleCanvas, hubbleDim]);
      for (const [cv, dim] of targets) {
        const rect = cv.getBoundingClientRect();
        dim.w = Math.max(260, rect.width);
        dim.h = Math.max(260, rect.height);
        cv.width = Math.round(dim.w * dpr);
        cv.height = Math.round(dim.h * dpr);
        const ctx = cv.getContext("2d");
        ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      }
      if (SN_DATA && FIT_DATA) drawHubble();
    }

    window.addEventListener("resize", resizeCanvases);
    resizeCanvases();
    selectModel(currentName);

    function getStateAtTime(model, tQuery) {
      const ts = model.t;
      const as = model.a;
      const vs = model.dadt;
      const n = ts.length;
      if (n === 0) return { t: 0, a: 0, dadt: 0, H: 0, collapsed: false };
      if (tQuery <= ts[0]) {
        const a0 = as[0];
        return { t: ts[0], a: a0, dadt: vs[0], H: a0 > 1e-6 ? vs[0] / a0 : 0, collapsed: false };
      }
      if (tQuery >= ts[n - 1]) {
        const aEnd = as[n - 1];
        const collapsed = aEnd <= 1e-3 && model.aMax > 0.1;
        return { t: ts[n - 1], a: aEnd, dadt: vs[n - 1], H: aEnd > 1e-6 ? vs[n - 1] / aEnd : 0, collapsed };
      }
      let lo = 0, hi = n - 1;
      while (hi - lo > 1) {
        const mid = (lo + hi) >> 1;
        if (ts[mid] <= tQuery) lo = mid; else hi = mid;
      }
      const span = ts[hi] - ts[lo];
      const f = span > 0 ? (tQuery - ts[lo]) / span : 0;
      const a = as[lo] + f * (as[hi] - as[lo]);
      const dadt = vs[lo] + f * (vs[hi] - vs[lo]);
      const collapsed = a <= 1e-3 && model.aMax > 0.1 && dadt < 0;
      return {
        t: tQuery,
        a,
        dadt,
        H: a > 1e-5 ? dadt / a : 0,
        collapsed
      };
    }

    function projectPoint(px, py, k, scalePx, cx, cy) {
      const r2 = px * px + py * py;
      let factor = 1.0;
      if (k === 1) {
        factor = 1.0 / (1.0 + 0.045 * r2);
      } else if (k === -1) {
        factor = 1.0 + 0.045 * Math.min(r2, 8.0);
      }
      return [cx + px * factor * scalePx, cy + py * factor * scalePx];
    }

    function drawGridLayer(ctx, stepComov, rangeCount, aEff, k, baseScale, cx, cy, alpha) {
      if (alpha <= 0.005) return;
      ctx.strokeStyle = `rgba(124, 156, 255, ${alpha.toFixed(3)})`;
      ctx.lineWidth = 1;
      const subStep = 0.25;
      for (let gx = -rangeCount; gx <= rangeCount; gx++) {
        ctx.beginPath();
        for (let gy = -rangeCount; gy <= rangeCount; gy += subStep) {
          const [sx, sy] = projectPoint(gx * stepComov * aEff, gy * stepComov * aEff, k, baseScale, cx, cy);
          if (gy === -rangeCount) ctx.moveTo(sx, sy); else ctx.lineTo(sx, sy);
        }
        ctx.stroke();
      }
      for (let gy = -rangeCount; gy <= rangeCount; gy++) {
        ctx.beginPath();
        for (let gx = -rangeCount; gx <= rangeCount; gx += subStep) {
          const [sx, sy] = projectPoint(gx * stepComov * aEff, gy * stepComov * aEff, k, baseScale, cx, cy);
          if (gx === -rangeCount) ctx.moveTo(sx, sy); else ctx.lineTo(sx, sy);
        }
        ctx.stroke();
      }
    }

    function drawSpace(state) {
      const { w, h } = spaceDim;
      const ctx = sCtx;
      ctx.clearRect(0, 0, w, h);

      const grad = ctx.createRadialGradient(w / 2, h / 2, 10, w / 2, h / 2, Math.max(w, h) * 0.65);
      grad.addColorStop(0, state.collapsed ? "#2b0d14" : "#0b142b");
      grad.addColorStop(1, "#03050c");
      ctx.fillStyle = grad;
      ctx.fillRect(0, 0, w, h);

      const cx = w / 2, cy = h / 2;
      const aRaw = Math.max(0.01, state.a);
      const baseScale = Math.min(w, h) * 0.22;
      const camZoom = 1.0 / Math.pow(1.0 + 0.45 * aRaw, 0.65);
      const aEff = aRaw * camZoom;
      const k = currentGeo.k;

      // 1. Malla comóvil con subdivisión pasiva por octavas
      if (aEff < 1.0) {
        drawGridLayer(ctx, 0.5, 5, aEff, k, baseScale, cx, cy, 0.20);
      } else {
        const logVal = Math.log2(aEff);
        const octave = Math.floor(logVal);
        const frac = logVal - octave;
        const majorStep = 0.5 / Math.pow(2, octave);
        const minorStep = majorStep / 2;
        drawGridLayer(ctx, majorStep, 6, aEff, k, baseScale, cx, cy, 0.20 * (1.0 - 0.35 * frac));
        drawGridLayer(ctx, minorStep, 8, aEff, k, baseScale, cx, cy, 0.20 * frac);
      }

      // 2. Anillo pasivo de referencia física (100 Mpc fijos)
      if (!state.collapsed) {
        const refPx = baseScale * 1.15 * camZoom;
        ctx.save();
        ctx.setLineDash([4, 5]);
        ctx.strokeStyle = "rgba(255, 255, 255, 0.16)";
        ctx.lineWidth = 1;
        ctx.beginPath();
        ctx.arc(cx, cy, refPx, 0, Math.PI * 2);
        ctx.stroke();
        ctx.restore();
        if (refPx > 26) {
          ctx.fillStyle = "rgba(203, 216, 238, 0.45)";
          ctx.font = "10px system-ui, sans-serif";
          ctx.fillText("100 Mpc", cx - 20, cy - refPx - 5);
        }
      }

      const shift = Math.max(-1, Math.min(1, state.dadt * 0.8));
      const rCol = shift >= 0 ? Math.round(210 + 45 * shift) : Math.round(140 + 70 * (1 + shift));
      const gCol = Math.round(205 - 55 * Math.abs(shift));
      const bCol = shift >= 0 ? Math.round(240 - 110 * shift) : 255;

      // 3. Partículas comóviles + estelas radiales de flujo de Hubble
      if (!state.collapsed) {
        const trailFactor = Math.max(-0.18, Math.min(0.22, state.dadt * 0.085));
        for (const p of particles) {
          const px = p.x * aEff;
          const py = p.y * aEff;
          const [sx, sy] = projectPoint(px, py, k, baseScale, cx, cy);
          if (sx < -25 || sx > w + 25 || sy < -25 || sy > h + 25) continue;

          if (Math.abs(trailFactor) > 0.004) {
            const aPrev = Math.max(0.005, aEff * (1.0 - trailFactor));
            const [tx, ty] = projectPoint(p.x * aPrev, p.y * aPrev, k, baseScale, cx, cy);
            const dx = sx - tx;
            const dy = sy - ty;
            if (dx * dx + dy * dy > 1.5) {
              ctx.strokeStyle = state.dadt >= 0
                ? `rgba(110, 185, 255, ${(p.alpha * 0.42).toFixed(2)})`
                : `rgba(192, 132, 252, ${(p.alpha * 0.45).toFixed(2)})`;
              ctx.lineWidth = Math.max(0.8, p.size * 0.7);
              ctx.beginPath();
              ctx.moveTo(tx, ty);
              ctx.lineTo(sx, sy);
              ctx.stroke();
            }
          }

          const distNorm = Math.min(1.0, Math.hypot(sx - cx, sy - cy) / (Math.min(w, h) * 0.55));
          const pR = state.dadt >= 0 ? Math.round(160 + 95 * distNorm) : 165;
          const pG = Math.round(215 - 65 * distNorm);
          const pB = state.dadt >= 0 ? Math.round(255 - 110 * distNorm) : 255;
          ctx.fillStyle = `rgba(${pR}, ${pG}, ${pB}, ${p.alpha.toFixed(2)})`;
          ctx.beginPath();
          ctx.arc(sx, sy, p.size, 0, Math.PI * 2);
          ctx.fill();
        }

        // 4. Galaxias principales
        for (const g of galaxies) {
          const px = g.x * aEff;
          const py = g.y * aEff;
          const [sx, sy] = projectPoint(px, py, k, baseScale, cx, cy);
          if (sx < -20 || sx > w + 20 || sy < -20 || sy > h + 20) continue;

          const rad = Math.max(1.2, g.r * (0.45 + 0.55 * camZoom));
          const glow = ctx.createRadialGradient(sx, sy, 0, sx, sy, rad * 3.2);
          glow.addColorStop(0, `rgba(${rCol}, ${gCol}, ${bCol}, 0.95)`);
          glow.addColorStop(0.4, `rgba(${rCol}, ${gCol}, ${bCol}, 0.35)`);
          glow.addColorStop(1, "rgba(0,0,0,0)");
          ctx.fillStyle = glow;
          ctx.beginPath();
          ctx.arc(sx, sy, rad * 3.2, 0, Math.PI * 2);
          ctx.fill();

          if (g.spiral && rad > 1.7) {
            ctx.save();
            ctx.translate(sx, sy);
            ctx.rotate(g.angle);
            ctx.strokeStyle = `rgba(${rCol}, ${gCol}, ${bCol}, 0.55)`;
            ctx.lineWidth = 1;
            ctx.beginPath();
            ctx.ellipse(0, 0, rad * 1.9, rad * 0.75, 0, 0, Math.PI * 2);
            ctx.stroke();
            ctx.restore();
          }
        }
      } else {
        const sg = ctx.createRadialGradient(cx, cy, 0, cx, cy, 42);
        sg.addColorStop(0, "rgba(255, 255, 255, 1)");
        sg.addColorStop(0.3, "rgba(120, 190, 255, 0.8)");
        sg.addColorStop(1, "rgba(0, 0, 0, 0)");
        ctx.fillStyle = sg;
        ctx.beginPath();
        ctx.arc(cx, cy, 42, 0, Math.PI * 2);
        ctx.fill();
      }

      // Observador central
      ctx.fillStyle = "#ffffff";
      ctx.beginPath();
      ctx.arc(cx, cy, 3.4, 0, Math.PI * 2);
      ctx.fill();

      // 5. Regla de escala física estilo mapa
      const pxPerMpc = (baseScale * 1.15 * camZoom) / 100.0;
      const niceSteps = [20, 50, 100, 200, 500, 1000];
      let chosenMpc = 100;
      for (const s of niceSteps) {
        if (s * pxPerMpc >= 52) {
          chosenMpc = s;
          break;
        }
      }
      const barPx = Math.min(w * 0.45, Math.max(24, chosenMpc * pxPerMpc));
      ctx.strokeStyle = "#e6edf7";
      ctx.lineWidth = 2;
      ctx.beginPath();
      ctx.moveTo(18, h - 22);
      ctx.lineTo(18 + barPx, h - 22);
      ctx.moveTo(18, h - 27); ctx.lineTo(18, h - 17);
      ctx.moveTo(18 + barPx, h - 27); ctx.lineTo(18 + barPx, h - 17);
      ctx.stroke();
      ctx.fillStyle = "#cbd8ee";
      ctx.font = "11px system-ui, sans-serif";
      ctx.fillText(`${chosenMpc} Mpc · zoom ${(camZoom * 100).toFixed(0)}%`, 18, h - 32);
    }

    const PAD = { top: 24, right: 20, bottom: 38, left: 48 };

    function drawPlot(state) {
      const { w, h } = plotDim;
      const ctx = pCtx;
      ctx.clearRect(0, 0, w, h);

      const pw = w - PAD.left - PAD.right;
      const ph = h - PAD.top - PAD.bottom;
      const tMax = Math.max(0.5, currentGeo.tMax);
      const xOf = t => PAD.left + (t / tMax) * pw;
      const yOf = a => PAD.top + ph - (Math.min(a, A_MAX_PLOT) / A_MAX_PLOT) * ph;

      ctx.strokeStyle = "rgba(124, 156, 255, 0.12)";
      ctx.lineWidth = 1;
      ctx.fillStyle = "#8fa3c8";
      ctx.font = "11px system-ui, sans-serif";

      const yTicks = 5;
      for (let i = 0; i <= yTicks; i++) {
        const aVal = (A_MAX_PLOT / yTicks) * i;
        const y = yOf(aVal);
        ctx.beginPath();
        ctx.moveTo(PAD.left, y);
        ctx.lineTo(PAD.left + pw, y);
        ctx.stroke();
        ctx.fillText(aVal.toFixed(1), 8, y + 4);
      }

      const xTicks = 5;
      for (let i = 0; i <= xTicks; i++) {
        const tVal = (tMax / xTicks) * i;
        const x = xOf(tVal);
        ctx.beginPath();
        ctx.moveTo(x, PAD.top);
        ctx.lineTo(x, PAD.top + ph);
        ctx.stroke();
        ctx.fillText(tVal.toFixed(1), x - 10, PAD.top + ph + 18);
      }

      if (1.0 <= A_MAX_PLOT) {
        const y1 = yOf(1.0);
        ctx.save();
        ctx.setLineDash([4, 4]);
        ctx.strokeStyle = "rgba(255, 255, 255, 0.28)";
        ctx.beginPath();
        ctx.moveTo(PAD.left, y1);
        ctx.lineTo(PAD.left + pw, y1);
        ctx.stroke();
        ctx.restore();
        ctx.fillStyle = "rgba(255,255,255,0.65)";
        ctx.fillText("a = 1 (Hoy)", PAD.left + 6, y1 - 5);
      }

      for (const name of MODEL_NAMES) {
        if (name === currentName) continue;
        const m = MODELS[name];
        ctx.strokeStyle = "rgba(143, 163, 200, 0.16)";
        ctx.lineWidth = 1;
        ctx.beginPath();
        for (let i = 0; i < m.t.length; i++) {
          const x = xOf(m.t[i]);
          const y = yOf(m.a[i]);
          if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
        }
        ctx.stroke();
      }

      ctx.strokeStyle = "rgba(78, 168, 255, 0.32)";
      ctx.lineWidth = 2;
      ctx.beginPath();
      for (let i = 0; i < currentGeo.t.length; i++) {
        const x = xOf(currentGeo.t[i]);
        const y = yOf(currentGeo.a[i]);
        if (i === 0) ctx.moveTo(x, y); else ctx.lineTo(x, y);
      }
      ctx.stroke();

      const grad = ctx.createLinearGradient(PAD.left, 0, PAD.left + pw, 0);
      grad.addColorStop(0, "#4ea8ff");
      grad.addColorStop(1, "#a855f7");
      ctx.strokeStyle = grad;
      ctx.lineWidth = 3;
      ctx.beginPath();
      let started = false;
      for (let i = 0; i < currentGeo.t.length; i++) {
        if (currentGeo.t[i] > state.t) break;
        const x = xOf(currentGeo.t[i]);
        const y = yOf(currentGeo.a[i]);
        if (!started) { ctx.moveTo(x, y); started = true; } else ctx.lineTo(x, y);
      }
      ctx.lineTo(xOf(state.t), yOf(state.a));
      ctx.stroke();

      const cx = xOf(state.t);
      const cy = yOf(state.a);
      ctx.strokeStyle = "rgba(255, 255, 255, 0.35)";
      ctx.lineWidth = 1;
      ctx.beginPath();
      ctx.moveTo(cx, PAD.top);
      ctx.lineTo(cx, PAD.top + ph);
      ctx.stroke();

      ctx.fillStyle = "#ffffff";
      ctx.beginPath();
      ctx.arc(cx, cy, 4.5, 0, Math.PI * 2);
      ctx.fill();
      ctx.strokeStyle = "#4ea8ff";
      ctx.lineWidth = 2;
      ctx.stroke();

      ctx.fillStyle = "#8fa3c8";
      ctx.fillText("Tiempo cósmico t", PAD.left + pw / 2 - 42, h - 6);
    }

    function drawHubble() {
      if (!SN_DATA || !FIT_DATA) return;
      const { w, h } = hubbleDim;
      const ctx = hCtx;
      ctx.clearRect(0, 0, w, h);

      const pad = { top: 20, right: 24, bottom: 36, left: 56 };
      const pw = w - pad.left - pad.right;
      const ph = h - pad.top - pad.bottom;
      const zMin = 0.01, zMax = 2.3;
      const muMin = 32.5, muMax = 47.0;
      const logMin = Math.log10(zMin), logMax = Math.log10(zMax);
      const xOf = z => pad.left + ((Math.log10(Math.max(z, zMin)) - logMin) / (logMax - logMin)) * pw;
      const yOf = mu => pad.top + ph - ((mu - muMin) / (muMax - muMin)) * ph;

      ctx.strokeStyle = "rgba(124, 156, 255, 0.12)";
      ctx.lineWidth = 1;
      ctx.fillStyle = "#8fa3c8";
      ctx.font = "11px system-ui, sans-serif";

      [0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0].forEach(zt => {
        const gx = xOf(zt);
        ctx.beginPath(); ctx.moveTo(gx, pad.top); ctx.lineTo(gx, pad.top + ph); ctx.stroke();
        ctx.fillText(zt.toString(), gx - 10, pad.top + ph + 16);
      });

      for (let muT = 34; muT <= 46; muT += 2) {
        const gy = yOf(muT);
        ctx.beginPath(); ctx.moveTo(pad.left, gy); ctx.lineTo(pad.left + pw, gy); ctx.stroke();
        ctx.fillText(muT.toString(), 16, gy + 4);
      }

      ctx.fillText("Corrimiento al rojo z (escala logarítmica)", pad.left + pw / 2 - 95, h - 6);
      ctx.save();
      ctx.translate(14, pad.top + ph / 2 + 55);
      ctx.rotate(-Math.PI / 2);
      ctx.fillText("Módulo de distancia μ [mag]", 0, 0);
      ctx.restore();

      ctx.fillStyle = "rgba(148, 163, 184, 0.35)";
      for (let i = 0; i < SN_DATA.z.length; i++) {
        const px = xOf(SN_DATA.z[i]);
        const py = yOf(SN_DATA.mu[i]);
        if (py >= pad.top && py <= pad.top + ph) {
          ctx.fillRect(px - 1.5, py - 1.5, 3, 3);
        }
      }

      ctx.strokeStyle = "#10b981";
      ctx.lineWidth = 2.4;
      ctx.beginPath();
      FIT_DATA.z_grid.forEach((zv, i) => {
        const px = xOf(zv), py = yOf(FIT_DATA.mu_grid[i]);
        if (i === 0) ctx.moveTo(px, py); else ctx.lineTo(px, py);
      });
      ctx.stroke();

      if (currentGeo.z_sn && currentGeo.z_sn.length > 0) {
        ctx.strokeStyle = "#4ea8ff";
        ctx.lineWidth = 2.6;
        ctx.setLineDash([6, 4]);
        ctx.beginPath();
        let started = false;
        currentGeo.z_sn.forEach((zv, i) => {
          const px = xOf(zv), py = yOf(currentGeo.mu_sn[i]);
          if (py >= pad.top && py <= pad.top + ph) {
            if (!started) { ctx.moveTo(px, py); started = true; } else ctx.lineTo(px, py);
          } else {
            started = false;
          }
        });
        ctx.stroke();
        ctx.setLineDash([]);
      } else {
        ctx.fillStyle = "#f87171";
        ctx.font = "13px system-ui, sans-serif";
        ctx.fillText("Este modelo colapsa antes de alcanzar a = 1 (sin época actual z = 0)", pad.left + 18, pad.top + 26);
      }
    }

    let scrubbing = false;
    function scrubAt(clientX) {
      const rect = plotCanvas.getBoundingClientRect();
      const pw = plotDim.w - PAD.left - PAD.right;
      const frac = Math.max(0, Math.min(1, (clientX - rect.left - PAD.left) / pw));
      simTime = frac * currentGeo.tMax;
    }

    plotCanvas.addEventListener("pointerdown", e => {
      scrubbing = true;
      playing = false;
      playBtn.textContent = "Reanudar";
      scrubAt(e.clientX);
    });

    window.addEventListener("pointermove", e => {
      if (scrubbing) scrubAt(e.clientX);
    });

    window.addEventListener("pointerup", () => {
      scrubbing = false;
    });

    let lastTs = performance.now();
    function loop(ts) {
      const dt = Math.min(0.05, (ts - lastTs) / 1000);
      lastTs = ts;
      if (playing) {
        const rate = Math.max(0.4, currentGeo.tMax / 10.0);
        simTime += dt * rate * speed;
        if (simTime >= currentGeo.tMax) {
          simTime = currentGeo.tMax;
          playing = false;
          playBtn.textContent = "Reanudar";
        }
      }
      const state = getStateAtTime(currentGeo, simTime);
      mTime.textContent = state.t.toFixed(3);
      mScale.textContent = state.a.toFixed(4);
      mVel.textContent = (state.dadt >= 0 ? "+" : "") + state.dadt.toFixed(4);
      mHubble.textContent = state.H.toFixed(4);
      mPhase.textContent = state.collapsed
        ? "Big Crunch (Colapso)"
        : (state.dadt < -1e-4 ? "Contracción" : "Expansión");
      drawSpace(state);
      drawPlot(state);
      requestAnimationFrame(loop);
    }

    requestAnimationFrame(loop);
  </script>
</body>
</html>
"""


def main():
    sn = load_pantheon(PANTHEON_FILE)
    fit = fit_supernovae(sn)
    models = load_models(CSV_FILE, sn)
    html_out = (
        HTML_TEMPLATE
        .replace("MODELS_JSON", json.dumps(models, ensure_ascii=False))
        .replace("SN_JSON", json.dumps(sn, ensure_ascii=False))
        .replace("FIT_JSON", json.dumps(fit, ensure_ascii=False))
    )
    with open(HTML_FILE, "w", encoding="utf-8") as f:
        f.write(html_out)
    print(f"Panel generado con éxito: {HTML_FILE} ({len(models)} modelos cargados)")


if __name__ == "__main__":
    main()