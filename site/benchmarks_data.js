window.SECONDSITE_BENCHMARKS = {
  gb1_mutual_harm: {
    title: "GB1 Calibration Fold — Strict Mutual-Harm Rescue (Rank #1)",
    subtitle: "11 impaired parents where both single mutations are individually damaging (fitness ≤ 0.25 WT). Every v0.1 baseline scored 0/11.",
    unit: "%",
    maxVal: 65,
    note: "Zero-Shot All-Atom Physics recovers 6/11 (54.5%) at Rank #1 and 7/11 (63.6%) in Top 10 without any wet-lab DMS labels. Track 2 ranks G41L/F/M/Y → V54G dead #1 (measured double fitness 0.68–2.38× WT).",
    bars: [
      { label: "v2.1 Zero-Shot All-Atom Physics", value: 54.5, detail: "6/11 Rank #1 · Zero DMS", kind: "primary" },
      { label: "v2.1 Zero-Shot Track 2 (Specific)", value: 36.4, detail: "4/11 Rank #1 · G41→V54G", kind: "secondary" },
      { label: "v0.1 Learned ESM-2 + Cα GBDT", value: 0.0, detail: "0/11 · Swamped by global effects", kind: "baseline" },
      { label: "v0.1 Additive Singles", value: 0.0, detail: "0/11 · Blind to reciprocal epistasis", kind: "baseline" },
      { label: "v0.1 Universal Suppressor", value: 0.0, detail: "0/11 · Misses local pocket rescues", kind: "baseline" },
      { label: "Random Baseline", value: 0.0, detail: "0/11", kind: "muted" }
    ]
  },
  ood_all_hit1: {
    title: "104-Protein Out-of-Cluster Benchmark — Zero-Shot Hit@1",
    subtitle: "87 rescuable out-of-cluster domains across 44 independent <30%-ID homology clusters (996 impaired parents; GB1 cluster held out).",
    unit: "%",
    maxVal: 35,
    note: "Dual-Track Pareto leads both <30% cluster-macro Hit@1 (28.33% vs 23.83% Random, Wilcoxon p = 0.0454) and parent-micro Hit@1 (22.09% vs 17.07%, +5.02 pp, 95% cluster-bootstrap CI [+1.09, +10.40] pp, BH-FDR q = 0.0075).",
    bars: [
      { label: "v2.1 Dual-Track Pareto (Combined)", value: 28.33, detail: "Cluster-macro · MRR 0.4262", kind: "primary" },
      { label: "3D Sidechain Proximity + Conserv.", value: 26.97, detail: "No inverse-folding stability", kind: "secondary" },
      { label: "Random Baseline", value: 23.83, detail: "Cluster-macro null", kind: "muted" },
      { label: "Track 1 Only (Global MPNN)", value: 23.53, detail: "Misses local pocket rescues", kind: "baseline" },
      { label: "MPNN Conditional Interaction Only", value: 20.51, detail: "Rigid-backbone only", kind: "baseline" },
      { label: "Track 2 Only (Specific)", value: 18.71, detail: "Needs Track 1 for folding rescues", kind: "baseline" }
    ]
  },
  ood_multisite_hit5: {
    title: "Multi-Site 3D Spatial Search — Zero-Shot Hit@5",
    subtitle: "9 out-of-cluster whole-domain search assays (≥5 partner sites; 348 parents across GRB2, YAP1, PABP, KRAS, avGFP, HIS7, AAV2, A4, GFPs).",
    unit: "%",
    maxVal: 60,
    note: "When searching across a real 3D protein structure (not a pre-selected 20×20 single-pair grid), Dual-Track Pareto lifts dataset-macro Hit@5 by +17.69 pp over Random (50.23% vs 32.54%).",
    bars: [
      { label: "v2.1 Dual-Track Pareto (Combined)", value: 50.23, detail: "+17.69 pp over Random", kind: "primary" },
      { label: "Track 1 Only (Global MPNN)", value: 47.30, detail: "Strong on folding-limited domains", kind: "secondary" },
      { label: "Track 2 Only (Specific 3D)", value: 42.20, detail: "Local pocket complementation", kind: "secondary" },
      { label: "3D Proximity + Conservation", value: 41.28, detail: "Geometry only", kind: "baseline" },
      { label: "All-Atom Physics Only", value: 40.84, detail: "Steric + Coulombic", kind: "baseline" },
      { label: "Random Baseline", value: 32.54, detail: "Dataset-macro null", kind: "muted" }
    ]
  },
  mode_b_mutual_harm: {
    title: "Mode B (DMS-Residual) — Strict Mutual-Harm Hit@1",
    subtitle: "15 matched domains across 12 <30%-ID clusters (128 strict mutual-harm parents where both single mutations are individually deleterious).",
    unit: "%",
    maxVal: 48,
    note: "Training strictly on background-specific epistatic residuals solves supervised target swamping: +16.86 pp cluster-macro Hit@1 over single-mutant additivity (95% cluster-bootstrap CI [+3.36, +30.15] pp). On human YAP1-WW, Mode B reaches 80.5% vs 65.5% Hit@5.",
    bars: [
      { label: "v2.1 Mode B: DMS Residual GBDT", value: 39.07, detail: "+16.86 pp vs Additive · CI [+3.36, +30.15]", kind: "primary" },
      { label: "3D Proximity + Conservation (Zero-Shot)", value: 34.38, detail: "Zero DMS labels", kind: "secondary" },
      { label: "All-Atom Physics Only (Zero-Shot)", value: 33.06, detail: "Zero DMS labels", kind: "secondary" },
      { label: "Track 2 Specific (Zero-Shot)", value: 29.56, detail: "Zero DMS labels", kind: "baseline" },
      { label: "DMS Universal Suppressor", value: 24.91, detail: "Global suppressor bias", kind: "baseline" },
      { label: "DMS Additive Singles", value: 22.55, detail: "Fails reciprocal epistasis", kind: "muted" }
    ]
  }
};

window.SECONDSITE_CLINICAL = {
  tp53: [
    { hotspot: "R249S", pairs: 6, medianPct: 97.24, qVal: "2.3e-5", sig: true, highlight: "H168R ranked #3 / 3,553 (99.94th Track 2 pct; 3.42 Å guanidinium mimic)" },
    { hotspot: "G245S", pairs: 8, medianPct: 85.14, qVal: "0.0079", sig: true, highlight: "Recovers M133L (#13), V203A (#128), N268D (#210) under Zn²⁺ guardrails" },
    { hotspot: "V157F", pairs: 5, medianPct: 75.56, qVal: "0.0452", sig: true, highlight: "Steric core clash buffered by Track 1 stabilizers + local pocket relief" },
    { hotspot: "M237I", pairs: 6, medianPct: 75.03, qVal: "0.0481", sig: true, highlight: "Significant enrichment across 3,553 guardrailed DBD mutations" },
    { hotspot: "Y220C", pairs: 5, medianPct: 60.70, qVal: "0.0716", sig: false, highlight: "Prospective Track 2 top-5 are all contacting aromatic cavity plugs: V147W/F, T155F, P151F, V147Y" }
  ],
  amr: [
    { system: "TEM-1 β-Lactamase", allele: "R164S", pairs: 5, pool: "4,807", medianPct: 92.26, qVal: "0.0022", note: "M182T ranked #1 / 4,807 (100.00th Track 1 pct; +5.38 Δℓ)" },
    { system: "HIV-1 Protease (1HPV)", allele: "D30N", pairs: 6, pool: "1,805", medianPct: 90.72, qVal: "0.0110", note: "Contacting N88D (3.56 Å) jumps 602 places: WT #612 → Track 2 #10 / 1,805 (99.50th)" },
    { system: "HIV-1 Protease (1HPV)", allele: "V82A", pairs: 6, pool: "1,805", medianPct: 88.44, qVal: "0.0110", note: "All 41 homodimer interface positions automatically mapped & annotated" },
    { system: "TEM-1 β-Lactamase", allele: "G238S", pairs: 6, pool: "4,807", medianPct: 87.22, qVal: "0.0055", note: "Global folding buffer M182T ranked #1 / 4,807 without mutating S70 triad" },
    { system: "HIV-1 Protease (1HPV)", allele: "I84V", pairs: 7, pool: "1,805", medianPct: 69.46, qVal: "0.0160", note: "All 5/5 alleles statistically significant (BH-FDR q ≤ 0.016)" }
  ],
  cpds: [
    { gene: "TP53", variant: "R273H", disease: "Li-Fraumeni", coord: "chr17:7673802:C>T", species: "Loxodonta africana (68.4%)", rescue: "D281H", dist: 2.89, carriers: "9/11 vs 0/96", qVal: "< 1e-5", rank: "#7 / 7,353", pct: "99.92%", mech: "electrostatic_rescue" },
    { gene: "TP53", variant: "R175H", disease: "Li-Fraumeni", coord: "chr17:7675088:C>T", species: "Loxodonta africana (68.4%)", rescue: "C182R", dist: 5.10, carriers: "8/11 vs 0/96", qVal: "< 1e-5", rank: "#17 / 7,353", pct: "99.78%", mech: "electrostatic_rescue" },
    { gene: "SOD1", variant: "E101K", disease: "ALS1", coord: "chr21:31667319:G>A", species: "Xiphophorus maculatus (69.9%)", rescue: "K24E", dist: 7.70, carriers: "6/19 vs 3/114", qVal: "0.0013", rank: "#8 / 2,736", pct: "99.74%", mech: "electrostatic_rescue" },
    { gene: "PMM2", variant: "D223N", disease: "CDG-Ia", coord: "chr16:8847751:G>A", species: "Cervus hanglu (78.1%)", rescue: "R190A", dist: 3.36, carriers: "1/1 vs 0/185", qVal: "0.0215", rank: "#13 / 4,446", pct: "99.73%", mech: "electrostatic_rescue" },
    { gene: "TTR", variant: "Y136S", disease: "Amyloidosis", coord: "chr18:31598638:A>C", species: "Bos grunniens (69.0%)", rescue: "A111T", dist: 3.88, carriers: "1/1 vs 0/118", qVal: "0.0269", rank: "#7 / 2,337", pct: "99.74%", mech: "cavity_fill" },
    { gene: "G6PD", variant: "R454C", disease: "CNSHA1", coord: "chrX:154532390:G>A", species: "Vicugna pacos (83.6%)", rescue: "Q449R", dist: 6.39, carriers: "1/4 vs 0/233", qVal: "0.0300", rank: "#16 / 9,101", pct: "99.84%", mech: "electrostatic_rescue" },
    { gene: "PMM2", variant: "R123Q", disease: "CDG-Ia", coord: "chr16:8811099:G>A", species: "Heterocephalus glaber (86.2%)", rescue: "G46R", dist: 6.99, carriers: "1/3 vs 0/197", qVal: "0.0300", rank: "#9 / 4,446", pct: "99.82%", mech: "electrostatic_rescue" },
    { gene: "OTC", variant: "R40H", disease: "OTC Deficiency", coord: "chrX:38367332:G>A", species: "Anolis carolinensis (74.6%)", rescue: "T49K", dist: 6.35, carriers: "1/1 vs 1/174", qVal: "0.0300", rank: "#12 / 5,833", pct: "99.81%", mech: "electrostatic_rescue" },
    { gene: "SOD1", variant: "L68R", disease: "ALS1", coord: "chr21:31666482:T>G", species: "Dasypus novemcinctus (81.2%)", rescue: "V104E", dist: 5.82, carriers: "1/1 vs 0/72", qVal: "0.0300", rank: "#14 / 2,736", pct: "99.52%", mech: "electrostatic_rescue" },
    { gene: "ACADM", variant: "Y67H", disease: "MCADD", coord: "chr1:75732724:T>C", species: "Cavia porcellus (81.3%)", rescue: "V119F", dist: 5.28, carriers: "1/1 vs 3/177", qVal: "0.0360", rank: "#6 / 6,935", pct: "99.93%", mech: "cavity_fill" },
    { gene: "SOD1", variant: "E22G", disease: "ALS1", coord: "chr21:31659834:A>G", species: "Ursus maritimus (75.0%)", rescue: "A2M", dist: 4.14, carriers: "1/1 vs 4/156", qVal: "0.0463", rank: "#7 / 2,736", pct: "99.78%", mech: "cavity_fill" }
  ]
};
