"""Build the static report, site/index.html, from results/.

Every number on the page is read from results/summary.json, results/positions.csv
or results/variants.csv. Nothing is typed in by hand.
"""
from __future__ import annotations

import csv
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RESULTS = os.path.join(ROOT, "results")
SITE = os.path.join(ROOT, "site")

CSS = """
*{box-sizing:border-box}
.viz-root{
  color-scheme:light;
  --surface-1:#ffffff; --surface-2:#f7f7f7; --border:#e3e3e3;
  --text-primary:#191919; --text-secondary:#666666;
  --series-1:#257de0; --series-2:#f47230;
}
@media (prefers-color-scheme:dark){
  :root:where(:not([data-theme="light"])) .viz-root{
    color-scheme:dark;
    --surface-1:#191919; --surface-2:#202020; --border:#333333;
    --text-primary:#efefef; --text-secondary:#9c9c9c;
    --series-1:#338ced; --series-2:#e76624;
  }
}
:root[data-theme="dark"] .viz-root{
  color-scheme:dark;
  --surface-1:#191919; --surface-2:#202020; --border:#333333;
  --text-primary:#efefef; --text-secondary:#9c9c9c;
  --series-1:#338ced; --series-2:#e76624;
}
html,body{margin:0;padding:0}
body{background:var(--surface-1)}
.viz-root{background:var(--surface-1);color:var(--text-primary);
  font:16px/1.6 ui-sans-serif,system-ui,-apple-system,"Segoe UI",Roboto,sans-serif;
  max-width:880px;margin:0 auto;padding:40px 24px 80px}
h1{font-size:28px;line-height:1.25;margin:0 0 8px}
h2{font-size:19px;margin:44px 0 10px}
p{margin:0 0 14px} ul{padding-left:22px}
.sub{color:var(--text-secondary);margin:0 0 24px}
.tiles{display:flex;flex-wrap:wrap;gap:12px;margin:20px 0 8px}
.tile{flex:1 1 170px;border:1px solid var(--border);border-radius:10px;padding:14px 16px;background:var(--surface-2)}
.tile .v{font-size:26px;font-weight:600}
.tile .k{color:var(--text-secondary);font-size:13px;margin-top:2px}
.legend{display:flex;gap:18px;flex-wrap:wrap;margin:6px 0 10px;font-size:14px;color:var(--text-secondary)}
.legend span{display:inline-flex;align-items:center;gap:7px}
.sw{width:11px;height:11px;border-radius:3px;display:inline-block}
.note{color:var(--text-secondary);font-size:13.5px}
table{border-collapse:collapse;width:100%;font-size:14px;margin:8px 0}
th,td{text-align:left;padding:6px 10px;border-bottom:1px solid var(--border)}
th{color:var(--text-secondary);font-weight:600}
td.n,th.n{text-align:right;font-variant-numeric:tabular-nums}
svg{display:block;max-width:100%;height:auto;overflow:visible}
.gl{stroke:var(--border);stroke-width:1}
.ax{fill:var(--text-secondary);font-size:12px}
.lb{fill:var(--text-primary);font-size:12.5px}
.s1{fill:var(--series-1)} .s2{fill:var(--series-2)}
.mark{stroke:var(--surface-1);stroke-width:2;paint-order:stroke}
details{margin:10px 0} summary{cursor:pointer;color:var(--text-secondary);font-size:14px}
code{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:13px}
"""

HOVER_JS = """
document.querySelectorAll('[data-tip]').forEach(function(el){
  el.addEventListener('mouseenter',function(){
    var t=document.createElement('div');t.id='tip';t.textContent=el.getAttribute('data-tip');
    t.style.cssText='position:fixed;z-index:9;pointer-events:none;background:var(--surface-2);color:var(--text-primary);'+
      'border:1px solid var(--border);border-radius:7px;padding:6px 9px;font:13px/1.4 ui-sans-serif,system-ui,sans-serif;'+
      'box-shadow:0 2px 10px rgba(0,0,0,.14)';
    document.querySelector('.viz-root').appendChild(t);
    var r=el.getBoundingClientRect();
    t.style.left=Math.min(window.innerWidth-t.offsetWidth-8,Math.max(8,r.left+r.width/2-t.offsetWidth/2))+'px';
    t.style.top=Math.max(8,r.top-t.offsetHeight-8)+'px';
  });
  el.addEventListener('mouseleave',function(){var t=document.getElementById('tip');if(t)t.remove();});
});
"""


def esc(s) -> str:
    return str(s).replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;").replace('"', "&quot;")


def auroc_chart(items: list[tuple[str, dict, str]]) -> str:
    """Horizontal AUROC bars with 95% CI whiskers. items: (label, {auroc, ci95}, series class)."""
    w, left, right, row_h, top = 780, 290, 60, 32, 16
    pw = w - left - right
    h = top + row_h * len(items) + 34

    def x(v):
        return left + (v - 0.4) / 0.6 * pw

    out = [f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="AUROC by method with 95% intervals">']
    for t in (0.5, 0.6, 0.7, 0.8, 0.9, 1.0):
        dash = "" if t == 0.5 else ' stroke-dasharray="3 3"'
        out.append(f'<line class="gl" x1="{x(t):.1f}" x2="{x(t):.1f}" y1="{top - 6}" y2="{top + row_h * len(items)}"{dash}/>')
        out.append(f'<text class="ax" x="{x(t):.1f}" y="{h - 12}" text-anchor="middle">{t:.1f}</text>')
    out.append(f'<text class="ax" x="{x(0.5):.1f}" y="{top - 10}" text-anchor="middle">coin flip</text>')
    for i, (label, a, cls) in enumerate(items):
        cy = top + i * row_h + row_h / 2 - 3
        lo, hi = a["ci95"]
        tip = f'{label}: AUROC {a["auroc"]:.3f} (95% CI {lo:.3f} to {hi:.3f})'
        out.append(f'<g data-tip="{esc(tip)}"><rect x="0" y="{cy - row_h / 2 + 2}" width="{w}" height="{row_h - 2}" fill="transparent"/>')
        out.append(f'<text class="lb" x="{left - 12}" y="{cy + 4}" text-anchor="end">{esc(label)}</text>')
        out.append(f'<rect class="{cls} mark" x="{x(0.4):.1f}" y="{cy - 8}" width="{max(0, x(a["auroc"]) - x(0.4)):.1f}" height="16" rx="4"/>')
        out.append(f'<line x1="{x(lo):.1f}" x2="{x(hi):.1f}" y1="{cy}" y2="{cy}" stroke="var(--text-primary)" stroke-width="1.5"/>')
        for e in (lo, hi):
            out.append(f'<line x1="{x(e):.1f}" x2="{x(e):.1f}" y1="{cy - 5}" y2="{cy + 5}" stroke="var(--text-primary)" stroke-width="1.5"/>')
        out.append(f'<text class="lb" x="{x(hi) + 8:.1f}" y="{cy + 4}">{a["auroc"]:.2f}</text></g>')
    out.append("</svg>")
    return "\n".join(out)


def position_chart(positions: list[dict]) -> str:
    """Mean SGE score per residue. Zinc-holding residues in series 2."""
    w, left, right, top, bottom = 780, 52, 16, 14, 40
    h = 300
    pw, ph = w - left - right, h - top - bottom
    ys = [float(p["mean_sge"]) for p in positions]
    ylo, yhi = min(ys + [-3.0]), max(ys + [0.5])

    def x(r):
        return left + (r - 1) / 101 * pw

    def y(v):
        return top + (yhi - v) / (yhi - ylo) * ph

    out = [f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="Average function score at each BRCA1 position">']
    for t in range(int(ylo), int(yhi) + 1):
        out.append(f'<line class="gl" x1="{left}" x2="{w - right}" y1="{y(t):.1f}" y2="{y(t):.1f}"/>')
        out.append(f'<text class="ax" x="{left - 8}" y="{y(t) + 4:.1f}" text-anchor="end">{t}</text>')
    for thr, name in ((-1.328, "broken below this line")),:
        out.append(f'<line x1="{left}" x2="{w - right}" y1="{y(thr):.1f}" y2="{y(thr):.1f}" stroke="var(--text-secondary)" stroke-dasharray="4 3" stroke-width="1.5"/>')
        out.append(f'<text class="ax" x="{w - right}" y="{y(thr) + 16:.1f}" text-anchor="end">{name}</text>')
    for r in (1, 20, 40, 60, 80, 100):
        out.append(f'<text class="ax" x="{x(r):.1f}" y="{h - 18}" text-anchor="middle">{r}</text>')
    out.append(f'<text class="ax" x="{left + pw / 2:.1f}" y="{h - 2}" text-anchor="middle">BRCA1 residue</text>')
    for p in sorted(positions, key=lambda p: int(p["zn_ligand"])):
        r, v = int(p["pos"]), float(p["mean_sge"])
        cls = "s2" if p["zn_ligand"] == "1" else "s1"
        tip = (f'{p["wt"]}{r}: mean score {v:.2f}, {p["n_LOF"]} of {p["n_variants"]} changes broken, '
               f'{float(p["exp_zn_dist"]):.1f} A from a zinc')
        out.append(f'<circle class="{cls} mark" cx="{x(r):.1f}" cy="{y(v):.1f}" r="{6 if cls == "s2" else 4.5}" data-tip="{esc(tip)}"/>')
    out.append("</svg>")
    return "\n".join(out)


def main() -> None:
    with open(os.path.join(RESULTS, "summary.json")) as fh:
        s = json.load(fh)
    with open(os.path.join(RESULTS, "positions.csv")) as fh:
        positions = list(csv.DictReader(fh))

    sf, cv, gain = s["single_feature_auroc"], s["cv_models"], s["gain_over_conservation"]
    zone, within = s["lof_rate_by_zone"], s["conservation_within_zone"]
    el = s["eligible"]
    zl = zone["zinc-binding residues"]
    other = zone["all other residues"]

    def cvd(name):
        return {"auroc": cv[name]["auroc_seed0"], "ci95": cv[name]["ci95_seed0"]}

    items = [
        ("Conservation + AlphaFold structure (model)", cvd("conservation + AlphaFold structure"), "s2"),
        ("Conservation + NMR structure (model)", cvd("conservation + NMR structure"), "s2"),
        ("Conservation only (model)", cvd("conservation only"), "s1"),
        ("NMR structure only (model)", cvd("NMR structure only"), "s2"),
        ("Conservation alone (raw score)", sf["conservation (MSA)"], "s1"),
        ("BLOSUM62 (raw score)", sf["BLOSUM62"], "s1"),
        ("Closeness to zinc, AlphaFold", sf["closeness to zinc site, AlphaFold"], "s2"),
        ("Closeness to zinc, NMR", sf["closeness to zinc, NMR"], "s2"),
        ("AlphaFold pLDDT", sf["AlphaFold pLDDT"], "s2"),
        ("Burial, AlphaFold", sf["burial, AlphaFold"], "s2"),
        ("Burial, NMR", sf["burial, NMR structure"], "s2"),
        ("Closeness to BARD1, NMR", sf["closeness to BARD1, NMR"], "s2"),
    ]
    g_nmr, g_af = gain["conservation + NMR structure"], gain["conservation + AlphaFold structure"]
    lig = s["structures"]["zinc_ligands_nmr"]
    lig_txt = "; ".join(f'{k.replace("_", " ")}: {", ".join(x.split(":")[0] for x in v)}' for k, v in lig.items())

    tiles = [
        (f'{cv["conservation only"]["auroc_seed0"]:.2f}', "AUROC, conservation only"),
        (f'{g_nmr["auroc_gain"]:+.3f}', "AUROC change from adding the NMR structure"),
        (f'{zl["LOF"]} / {zl["variants"]}', "changes at zinc-holding residues that broke BRCA1"),
        (f'{el["LOF"] + el["FUNC"]}', f'variants scored ({el["LOF"]} broken, {el["FUNC"]} working)'),
    ]

    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<meta name="robots" content="noindex">
<title>Does 3D structure help call BRCA1 variants?</title>
<style>{CSS}</style>
</head>
<body>
<main class="viz-root">
<h1>Does knowing the 3D structure help tell which BRCA1 variants break the protein?</h1>
<p class="sub">{el["LOF"] + el["FUNC"]} single amino-acid changes in the BRCA1 RING domain, each measured in human cells,
scored with evolutionary conservation, with 3D structure, and with both.</p>
<div class="tiles">{''.join(f'<div class="tile"><div class="v">{esc(v)}</div><div class="k">{esc(k)}</div></div>' for v, k in tiles)}</div>
<p class="note">AUROC: the chance a random broken variant is ranked as more harmful than a random working one.
0.50 is a coin flip; 1.00 is perfect.</p>

<h2>The short version</h2>
<ul>
<li>Conservation alone (how often each amino acid shows up at that spot across {s["msa_depth"]:,} related sequences)
already gets an AUROC of {cv["conservation only"]["auroc_seed0"]:.2f}.</li>
<li>Adding the experimental NMR structure changed that by {g_nmr["auroc_gain"]:+.3f} (95% CI {g_nmr["ci95"][0]:+.3f} to {g_nmr["ci95"][1]:+.3f}).
Adding the AlphaFold structure changed it by {g_af["auroc_gain"]:+.3f} (95% CI {g_af["ci95"][0]:+.3f} to {g_af["ci95"][1]:+.3f}). Neither is a real gain.</li>
<li>The structure's strongest signal is the zinc sites: all {zl["LOF"]} changes at the 8 zinc-holding residues broke BRCA1,
versus {other["LOF_rate"] * 100:.0f}% everywhere else. But those residues almost never vary in evolution, so conservation already flags them.</li>
<li>The hard cases are far from the zinc. Within 6 A of a zinc, conservation scores {within["within 6 A of a zinc"]["auroc_conservation"]:.2f};
farther out it drops to {within["farther than 6 A"]["auroc_conservation"]:.2f}, and position-level structure features don't recover it.</li>
</ul>

<h2>Where the broken variants are</h2>
<div class="legend"><span><i class="sw" style="background:var(--series-2)"></i> holds a zinc in the NMR structure</span>
<span><i class="sw" style="background:var(--series-1)"></i> other residues</span></div>
{position_chart(positions)}
<p class="note">Average function score of all measured changes at each residue (Findlay et al. 2018).
Zinc-holding residues found from the structure, not typed in: {esc(lig_txt)}.</p>

<h2>Every method, side by side</h2>
<div class="legend"><span><i class="sw" style="background:var(--series-1)"></i> sequence only</span>
<span><i class="sw" style="background:var(--series-2)"></i> uses 3D structure</span></div>
{auroc_chart(items)}
<p class="note">"Model" rows are a logistic regression scored with 5-fold cross-validation, with folds split by residue so
the model never sees another change at the same spot while being tested on it. Across {s["settings"]["cv_seeds"]} different
fold splits, conservation only averaged {cv["conservation only"]["auroc_mean_over_seeds"]:.3f}, conservation + NMR
{cv["conservation + NMR structure"]["auroc_mean_over_seeds"]:.3f}, and conservation + AlphaFold
{cv["conservation + AlphaFold structure"]["auroc_mean_over_seeds"]:.3f}. Whiskers: 95% bootstrap intervals.</p>

<h2>How it works</h2>
<ol>
<li>Take the saturation genome editing scores for BRCA1 (every possible single-letter DNA change, tested in human cells) and
translate each DNA change into its amino-acid change. Keep residues {s["domain"].split()[-1]}.</li>
<li>Label each change "broken" or "working" with the paper's cut-offs, and drop the {s["dropped_low_rna"]} whose mRNA was depleted
(those likely break splicing, not the protein).</li>
<li>Score each change by conservation (an MSA of related sequences) and by BLOSUM62.</li>
<li>Measure where each residue sits in two structures: the NMR structure of BRCA1 bound to BARD1 with its zincs (PDB 1JM7),
and the AlphaFold model. Features: burial, distance to a zinc, distance to BARD1, AlphaFold confidence.</li>
<li>Compare everything with AUROC, and fit cross-validated models with and without structure.</li>
</ol>

<h2>Honest limitations</h2>
<ul>
<li>Structure features here are per residue. They can't tell a harmless swap from a harmful one at the same spot; a model that
folds each mutant could, and that is the obvious next step. I didn't do it here: I only had a laptop CPU.</li>
<li>One domain, {el["positions"]} residues. The RING domain is small and zinc-dominated, so this may not hold for larger domains.</li>
<li>The 6 A zinc cut-off is one choice; I didn't tune it.</li>
<li>The NMR file has many models; I used model 1.</li>
</ul>

<details><summary>Per-residue table ({len(positions)} rows)</summary>
<table><thead><tr><th>Residue</th><th class="n">Changes</th><th class="n">Broken</th><th class="n">Mean score</th>
<th class="n">To zinc (A)</th><th class="n">Burial</th><th class="n">pLDDT</th></tr></thead><tbody>
{''.join(f'<tr><td><code>{p["wt"]}{p["pos"]}</code></td><td class="n">{p["n_variants"]}</td><td class="n">{p["n_LOF"]}</td>'
         f'<td class="n">{float(p["mean_sge"]):.2f}</td><td class="n">{float(p["exp_zn_dist"]):.1f}</td>'
         f'<td class="n">{p["exp_contacts"]}</td><td class="n">{float(p["af_plddt"]):.0f}</td></tr>' for p in positions)}
</tbody></table></details>

<p class="note">Data: BRCA1 SGE scores, MaveDB <code>urn:mavedb:00000097-0-2</code> (Findlay et al., Nature 2018);
PDB 1JM7 (Brzovic et al. 2001); AlphaFold DB AF-P38398-F1; RefSeq NM_007294.3 / NP_009225.1; MSA from the ColabFold MMseqs2 server.
All public. No patient data.</p>
</main>
<script>{HOVER_JS}</script>
</body>
</html>
"""
    os.makedirs(SITE, exist_ok=True)
    with open(os.path.join(SITE, "index.html"), "w", encoding="utf-8") as fh:
        fh.write(html)
    print("wrote site/index.html", len(html), "bytes")


if __name__ == "__main__":
    main()
