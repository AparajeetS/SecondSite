"""Standalone figures and a portable, offline retrospective result explorer."""
from __future__ import annotations

import html
import json
from pathlib import Path

import numpy as np
import pandas as pd

LABELS = {
    "random": "Random ranking", "best_single": "Best single effect", "additive_singles": "Additive singles",
    "global_epistasis": "Global epistasis", "universal_suppressor": "Universal suppressor",
    "sequence_chemistry": "Sequence + chemistry", "structure_added": "+ AlphaFold geometry", "esm_added": "+ Protein language model",
    "esm_conditional": "Direct ESM conditional", "esm_context_shift": "Direct ESM context shift",
    "esm_interaction": "Direct ESM symmetric interaction",
}


def make_report(project_dir: Path | str, results_dir: Path | str) -> Path:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from .structure import _read_ca_records, _map_assay_domain
    root, out = Path(project_dir), Path(results_dir)
    if not out.is_absolute():
        out = root / out
    metrics = json.loads((out / "metrics.json").read_text(encoding="utf-8"))
    table = pd.read_csv(out / "top_candidates.csv.gz")
    method_col = "model" if "model" in table else "method"
    table = table.rename(columns={method_col: "method"})
    parent = pd.read_csv(out / "per_parent.csv")
    models = metrics["models"]
    selected = metrics["selected_model"]
    chosen = models[selected]
    figures = out / "figures"
    figures.mkdir(exist_ok=True)
    order = [k for k in LABELS if k in models and k != "best_single"]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(figsize=(10.5, max(5.4, .48 * len(order) + 2.2)), layout="constrained")
    colors = ["#117f79" if k == selected else "#9bb6bd" for k in order]
    bars = ax.barh([LABELS[k] for k in order], [100 * models[k]["hit_at_5"] for k in order], color=colors)
    ax.invert_yaxis()
    for bar, key in zip(bars, order):
        ax.text(bar.get_width() + .7, bar.get_y() + bar.get_height() / 2, f'{100*models[key]["hit_at_5"]:.1f}%', va="center", fontsize=11)
    ceiling = 100 * chosen["rescued_parent_upper_bound"]
    ax.axvline(ceiling, color="#c27738", linestyle="--", label=f"Any-rescue pool ceiling: {ceiling:.1f}%")
    ax.set(xlabel="Damaged parents with ≥1 measured rescue among top 5 (%)", xlim=(0, max(ceiling + 9, 65)),
           title=f'Second-site rescue on held-out GB1 positions\n{chosen["eligible_parent_count"]} damaged parents · five site folds · singles known')
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -0.17), frameon=False, fontsize=9)
    ax.grid(axis="x", alpha=.15)
    fig.savefig(figures / "rescue_benchmark.png", dpi=180)
    fig.savefig(figures / "rescue_benchmark.svg")
    plt.close(fig)
    selected_parent = parent.loc[parent.model == selected]
    fig, ax = plt.subplots(figsize=(10.5, 4.8), layout="constrained")
    summary = selected_parent.groupby("parent_site").agg(success=("hit_at_5", "mean"), n=("parent_mutation", "size"), possible=("rescue_possible", "mean"))
    ax.bar(summary.index, summary.possible, color="#dbe3e6", label="Any measured rescue in permitted pool")
    ax.bar(summary.index, summary.success, color="#117f79", label="Rescue found in top 5")
    ax.set(xlabel="Original assay residue number", ylabel="Fraction of damaged substitutions", ylim=(0, 1.05), title="Which damaged positions can the recommender help?")
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(figures / "rescue_by_position.png", dpi=180)
    plt.close(fig)
    domain = _map_assay_domain(_read_ca_records(root / "data" / "structure" / "SPG1_STRSG.pdb"))
    coords = domain[["assay_site", "aa", "x", "y", "z", "plddt"]].to_dict("records")
    columns = [c for c in ["mutation_a", "mutation_b", "site_a", "site_b", "single_a", "single_b", "double_fitness", "score", "rank", "fold", "method"] if c in table]
    records = table[columns].replace([np.inf, -np.inf], np.nan).round(6).to_dict("records")
    delta = metrics.get("bootstrap_deltas", {}).get("sequence_chemistry", {}).get("hit_at_5")
    delta_text = ""
    if delta:
        delta_text = f'Geometry minus sequence/chemistry: {delta["delta"]*100:+.1f} percentage points; site-bootstrap 95% interval [{delta["ci95_low"]*100:+.1f}, {delta["ci95_high"]*100:+.1f}].'
        if delta["delta"] == 0 and delta["ci95_low"] == 0 and delta["ci95_high"] == 0:
            delta_text += " The methods had identical per-parent hit@5 outcomes. This interval conditions on these fitted models; it does not establish general equivalence or zero uncertainty."
    esm_run = "esm_added" in models
    direct_run = "esm_conditional" in models
    scope = "This is a within-GB1, whole-site-held-out benchmark on published binding data. All measured single-mutant effects remain available. No new wet-lab experiments were performed."
    scope += " This directory includes an exploratory ESM covariate comparison." if esm_run else " This is the CPU/geometry comparison; optional ESM inference is a separate extension."
    if direct_run:
        scope += " Direct ESM score diagnostics were specified after inspecting the learned-ESM results. They use frozen sequence scores without fitting to double-mutant outcomes; measured singles still define eligible parents and the restricted subgroup."
    if metrics.get("analysis") == "both_single_harmful":
        scope += " This exploratory subgroup requires BOTH single-mutant fitnesses <=0.25. The original score cache is re-ranked on that restricted candidate pool, without refitting."
    summary_lines = ["# SecondSite: retrospective results", "", scope, "", "| Method | Hit@1 | Hit@5 | Hit@10 |", "|---|---:|---:|---:|"]
    for name in order:
        m = models[name]
        summary_lines.append(f'| {LABELS[name]} | {m["hit_at_1"]:.1%} | {m["hit_at_5"]:.1%} | {m["hit_at_10"]:.1%} |')
    limits = "These results do not demonstrate a molecular rescue mechanism or generalization to another protein. Robustness refits and external-protein validation remain future work."
    summary_lines.extend(["", f'Eligible damaged parents: {chosen["eligible_parent_count"]}. Any-rescue ceiling in evaluated candidate pools: {chosen["rescued_parent_upper_bound"]:.1%}.', "", delta_text, "", "Damage means <=25% WT single-mutant binding-selection enrichment. Rescue means >=50% WT double-mutant enrichment, with original damage retained. This assay readout is not a direct measurement of binding affinity or occupancy. All methods use the same eligible measured candidates. Reported bootstrap intervals cluster parents by their damaged residue and condition on fitted models.", "", limits])
    (out / "RESULTS.md").write_text("\n".join(summary_lines) + "\n", encoding="utf-8")
    payload = json.dumps({"records": records, "coords": coords, "models": models, "labels": LABELS, "selected": selected}, allow_nan=False).replace("</", "<\\/")
    page = TEMPLATE.replace("__PAYLOAD__", payload).replace("__DELTA__", html.escape(delta_text)).replace("__SCOPE__", html.escape(scope))
    if metrics.get("analysis") == "both_single_harmful":
        page = page.replace("Independent research · initial CPU benchmark", "Exploratory analysis · both single mutations harmful")
        page = page.replace("An impaired single mutant has at most 25% of WT binding; a rescuing double has at least 50%.", "Both constituent single mutants have at most 25% of WT binding; a rescuing double has at least 50%.")
    elif (out / "subgroups" / "both_single_harmful" / "metrics.json").exists():
        page = page.replace("<section class=\"scope\">", '<section class="panel"><h2>The harder compensation test</h2><p>What happens when both individual substitutions are damaging? <a href="subgroups/both_single_harmful/report.html">Inspect the separately reranked subgroup</a>.</p></section><section class="scope">')
    if esm_run:
        page = page.replace("Independent research · initial CPU benchmark", "Independent research · exploratory ESM comparison")
    if direct_run:
        page = page.replace("Independent research · exploratory ESM comparison", "Exploratory analysis · direct sequence scores")
        page = page.replace("Measured single effects at all sites, plus training doubles outside the held-out positions. The structural model adds AlphaFold reference distances, contacts, graph neighborhoods, confidence, and an exposure proxy.", "Learned comparators use measured single effects and training doubles outside the held-out positions. Direct ESM rankings use frozen sequence probabilities; measured singles still define eligible parents and restricted candidate pools. AlphaFold reference geometry supplies structural context.")
        relative_case = "../../figures/conditional_rescue_case.png" if metrics.get("analysis") == "both_single_harmful" else "figures/conditional_rescue_case.png"
        if (out / relative_case).exists():
            case_panel = '<section class="panel"><h2>A known compensatory pair</h2><p>In the restricted both-single-harmful pools, direct ESM interaction scoring retrieves G9L + L12G: one published pair, evaluated in both directions. The singles have 19.6% and 17.9% WT-relative enrichment; the double reaches 52.9%. This post-primary case does not establish an overall method advantage.</p><img src="' + relative_case + '" alt="Measured single and double enrichment for G9L plus L12G, with AlphaFold reference context"></section>'
            page = page.replace('<section class="scope">', case_panel + '<section class="scope">')
    output = out / "report.html"
    output.write_text(page, encoding="utf-8")
    return output


TEMPLATE = r'''<!doctype html>
<html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>SecondSite · protein mutation rescue</title><link rel="icon" href="data:,">
<style>
:root{--ink:#193541;--teal:#117f79;--paper:#f4f5f1;--line:#d6dfdf}*{box-sizing:border-box}body{margin:0;background:var(--paper);color:var(--ink);font:16px/1.6 system-ui,sans-serif}main{max-width:1180px;margin:auto;padding:48px 28px}header{display:flex;justify-content:space-between;gap:30px;align-items:start}.eyebrow{font-size:12px;text-transform:uppercase;letter-spacing:.16em;color:var(--teal);font-weight:700}h1{font-size:clamp(36px,6vw,64px);line-height:1.05;letter-spacing:-.045em;margin:12px 0 18px}h2{font-size:23px;line-height:1.3;margin:0 0 12px}p{max-width:850px}.badge{border:1px solid var(--line);border-radius:24px;padding:8px 14px;font-size:12px;white-space:nowrap}section{margin-top:36px}.cards{display:grid;grid-template-columns:repeat(3,1fr);gap:16px}.card,.panel{background:white;border:1px solid var(--line);border-radius:16px;padding:22px}.value{font-size:34px;font-weight:700;letter-spacing:-.04em}.muted{font-size:13px;color:#5d747b}.grid{display:grid;grid-template-columns:1fr 1.15fr;gap:20px}label{font-size:13px;font-weight:600;display:block}select{width:100%;padding:10px;border:1px solid var(--line);border-radius:8px;color:var(--ink);background:white;font:inherit}.controls{display:grid;grid-template-columns:1fr 1fr;gap:14px;margin-bottom:18px}table{width:100%;border-collapse:collapse;font-size:13px}th,td{padding:10px 7px;text-align:left;border-bottom:1px solid #e7eceb}th{font-size:11px;text-transform:uppercase;letter-spacing:.04em}tbody tr{cursor:pointer}tbody tr.active{background:#e7f3f0}.pill{display:inline-block;font-size:11px;padding:3px 7px;border-radius:12px;background:#e8eeed}.yes{color:#0b6d46;background:#e2f5e9}canvas{width:100%;height:330px;background:#f8faf8;border-radius:12px;touch-action:none;cursor:grab}.legend{display:flex;gap:20px;font-size:12px}.dot{display:inline-block;width:9px;height:9px;border-radius:50%;margin-right:5px}img{width:100%;display:block;border-radius:10px}.note{border-left:3px solid #c27738;padding:8px 18px;font-size:14px;background:#fffaf1}.scope{display:grid;grid-template-columns:1fr 1fr;gap:20px}a{color:var(--teal)}footer{margin:40px 0;font-size:12px;color:#5d747b}@media(max-width:800px){header{display:block}.badge{display:inline-block;margin-top:8px}.grid,.scope{grid-template-columns:1fr}.cards{grid-template-columns:1fr}.controls{grid-template-columns:1fr}main{padding:30px 18px}}
</style><main>
<header><div><div class="eyebrow">Independent research · initial CPU benchmark</div><h1>Can a second mutation<br>repair the first?</h1><p>SecondSite ranks compensating mutations while retaining the original damage. This explorer checks held-out predictions against published measurements of GB1 binding.</p></div><span class="badge">AlphaFold structure + experimental function</span></header>
<section class="cards"><div class="card"><div class="muted">Damaged variants evaluated</div><div id="parents" class="value"></div><div class="muted">All damaged parents remain in the denominator.</div></div><div class="card"><div class="muted">Geometry model · rescue found in top 5</div><div id="hit" class="value"></div><div class="muted">Five whole-residue held-out folds.</div></div><div class="card"><div class="muted">Any-rescue ceiling in candidate pools</div><div id="ceiling" class="value"></div><div class="muted">Availability in this dataset, not a biological limit.</div></div></section>
<section class="grid"><div class="panel"><h2>Explore a damaged protein</h2><p class="muted">Choose a parent and method. Select a recommendation to highlight its position. Every recommendation comes from a model that excluded double mutants involving the damaged position.</p><div class="controls"><label>Original damaging mutation<select id="parent"></select></label><label>Ranking method<select id="method"></select></label></div><p id="parentnote" class="muted"></p><table><thead><tr><th>Second mutation</th><th>Observed binding</th><th>Recovery ≥50% WT</th></tr></thead><tbody id="rows"></tbody></table><p class="muted">Observed binding is published experimental evidence shown after ranking. A higher model score alone is not evidence of rescue.</p></div><div class="panel"><h2>Where could compensation occur?</h2><canvas id="protein" aria-label="Rotatable AlphaFold C-alpha trace of the GB1 domain"></canvas><div class="legend"><span><i class="dot" style="background:#d07046"></i>Original damage</span><span><i class="dot" style="background:#117f79"></i>Selected second mutation</span></div><p id="geometry" class="muted"></p><p class="muted">Drag to rotate the Cα trace. Static reference geometry suggests context; it does not establish the molecular mechanism of rescue.</p></div></section>
<section class="panel"><h2>Does geometry improve the recommendations?</h2><img src="figures/rescue_benchmark.png" alt="Held-out top-five rescue success for every baseline and geometry model"><p class="note">__DELTA__</p><p class="muted">__SCOPE__</p></section>
<section class="scope"><div class="panel"><h2>What was measured</h2><p>Published GB1 binding selection. An impaired single mutant has at most 25% of WT binding; a rescuing double has at least 50%. Percentages mean WT-relative binding-selection enrichment, not directly measured affinity or occupancy. Input counts must be at least 20. The original mutation is always retained.</p></div><div class="panel"><h2>What the model knew</h2><p>Measured single effects at all sites, plus training doubles outside the held-out positions. The structural model adds AlphaFold reference distances, contacts, graph neighborhoods, confidence, and an exposure proxy.</p></div></section>
<footer>Retrospective, single-protein study. No new wet-lab validation or disease-treatment claim. Sources: <a href="https://doi.org/10.1016/j.cub.2014.09.072">Olson et al. (2014)</a> · <a href="https://github.com/OATML-Markslab/ProteinGym">ProteinGym</a>. Full configuration, provenance, folds and per-parent results accompany this file.</footer>
</main><script>
const DATA=__PAYLOAD__;const pct=x=>(100*x).toFixed(1)+'%';
const model=DATA.models[DATA.selected];document.getElementById('parents').textContent=model.eligible_parent_count;document.getElementById('hit').textContent=pct(model.hit_at_5);document.getElementById('ceiling').textContent=pct(model.rescued_parent_upper_bound);
const parent=document.getElementById('parent'),method=document.getElementById('method');const parents=[...new Set(DATA.records.map(r=>r.mutation_a))].sort((a,b)=>parseInt(a.slice(1))-parseInt(b.slice(1))||a.localeCompare(b));for(const p of parents)parent.add(new Option(p,p));for(const m of Object.keys(DATA.models))method.add(new Option(DATA.labels[m]||m,m));method.value=DATA.selected;
let selected=null,rotX=.2,rotY=-.4,drag=null;const canvas=document.getElementById('protein'),ctx=canvas.getContext('2d');
function show(){const rows=DATA.records.filter(r=>r.mutation_a===parent.value&&r.method===method.value).sort((a,b)=>a.rank-b.rank).slice(0,5);const body=document.getElementById('rows');body.innerHTML='';if(!rows.length)return;document.getElementById('parentnote').textContent=`Parent ${parent.value}: measured binding ${pct(rows[0].single_a)} of WT. Training fold excludes its whole residue position.`;rows.forEach((r,i)=>{const tr=document.createElement('tr');tr.innerHTML=`<td><strong>${r.mutation_b}</strong></td><td>${pct(r.double_fitness)}</td><td><span class="pill ${r.double_fitness>=.5?'yes':''}">${r.double_fitness>=.5?'Recovered':'Below threshold'}</span></td>`;tr.onclick=()=>{selected=r;[...body.children].forEach(x=>x.classList.remove('active'));tr.classList.add('active');draw();};body.append(tr);if(i===0)tr.click();});}
function draw(){if(!selected)return;const dpr=window.devicePixelRatio||1,w=canvas.clientWidth,h=330;canvas.width=w*dpr;canvas.height=h*dpr;ctx.scale(dpr,dpr);ctx.clearRect(0,0,w,h);const c=DATA.coords;const means=['x','y','z'].map(k=>c.reduce((s,p)=>s+p[k],0)/c.length);const points=c.map(p=>{let x=p.x-means[0],y=p.y-means[1],z=p.z-means[2];let xx=x*Math.cos(rotY)+z*Math.sin(rotY),zz=-x*Math.sin(rotY)+z*Math.cos(rotY);let yy=y*Math.cos(rotX)-zz*Math.sin(rotX);return {...p,px:w/2+xx*6,py:h/2+yy*6,z:zz};});ctx.lineWidth=3;ctx.strokeStyle='#b5c7cc';ctx.beginPath();points.forEach((p,i)=>i?ctx.lineTo(p.px,p.py):ctx.moveTo(p.px,p.py));ctx.stroke();const a=points.find(p=>p.assay_site===selected.site_a),b=points.find(p=>p.assay_site===selected.site_b);ctx.setLineDash([5,5]);ctx.strokeStyle='#455e68';ctx.beginPath();ctx.moveTo(a.px,a.py);ctx.lineTo(b.px,b.py);ctx.stroke();ctx.setLineDash([]);points.forEach(p=>{ctx.fillStyle=p===a?'#d07046':p===b?'#117f79':'#7f9fa9';ctx.beginPath();ctx.arc(p.px,p.py,p===a||p===b?7:2.7,0,Math.PI*2);ctx.fill();});ctx.font='bold 13px system-ui';ctx.fillStyle='#193541';ctx.fillText(selected.mutation_a,a.px+10,a.py-9);ctx.fillText(selected.mutation_b,b.px+10,b.py+18);const pa=c.find(p=>p.assay_site===selected.site_a),pb=c.find(p=>p.assay_site===selected.site_b);const dist=Math.hypot(pa.x-pb.x,pa.y-pb.y,pa.z-pb.z);document.getElementById('geometry').textContent=`Reference Cα distance: ${dist.toFixed(1)} Å. This recommendation retains ${selected.mutation_a} and adds ${selected.mutation_b}.`;}
parent.onchange=show;method.onchange=show;canvas.onpointerdown=e=>{drag=[e.clientX,e.clientY];canvas.setPointerCapture(e.pointerId)};canvas.onpointermove=e=>{if(drag){rotY+=(e.clientX-drag[0])*.012;rotX+=(e.clientY-drag[1])*.012;drag=[e.clientX,e.clientY];draw();}};canvas.onpointerup=()=>drag=null;window.addEventListener('resize',draw);show();
</script></html>'''
