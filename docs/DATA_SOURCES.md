# Data and structure attribution

## Experimental phenotype

Olson CA, Wu NC, Sun R. A comprehensive biophysical description of pairwise epistasis throughout an entire protein domain. *Current Biology* 24:2643–2651 (2014). https://doi.org/10.1016/j.cub.2014.09.072

The downloader uses the MAVE-NN reformatted source workbook: https://raw.githubusercontent.com/jbkinney/mavenn/master/mavenn/examples/datasets/raw/gb1_raw.xlsx . Its schema and preprocessing are documented at https://mavenn.readthedocs.io/en/latest/datasets/dataset_gb1.html . Original supplementary source: https://ars.els-cdn.com/content/image/1-s2.0-S0960982214012688-mmc2.xlsx . The source experiments belong to their authors; the project's software license does not relicense source data.

Pinned workbook SHA256: `6ace03dfe5f50bff9ea0224099f6927622dfe439852519e1d39f59695c676453`.

All 535,917 raw double-mutant rows and 1,045 supplied single effects are validated against the 55-residue sequence. Input and selection counts are preserved. WT input count is 1,759,616; WT selected count is 3,041,819. Double enrichment uses pseudocount one and WT normalization, as documented by MAVE-NN. Single effects retain the source's rounded values.

## AlphaFold reference

Source archive: https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/ProteinGym_AF2_structures.zip . Member `ProteinGym_AF2_structures/SPG1_STRSG.pdb`. This model is supplied by ProteinGym; no new AlphaFold inference is claimed.

Archive SHA256: `ed8611bf12cfb840ea1c2561be36254901008610a49b1be475e917b6c5d6d56a`.

PDB SHA256: `91a324a521fde27e12757516606a349d6f7ab37b7249fdeecb3716667a4b8bb6`.

Exact assay sequence maps to chain A residues 228–282. Residues from the rest of the full-length protein are not used for domain geometry. Reference confidence comes from the AlphaFold PDB B-factor field. Training exposure is unknown. Cite ProteinGym and the AlphaFold work when reusing the reference. Source data/model terms remain those of their original providers, separate from this repository's software license.

## Optional sequence model

ESM-2, default `facebook/esm2_t30_150M_UR50D`, is used only for frozen inference. Model revision and runtime are saved with the cache. Protein language-model log odds are not measured binding or proof of molecular mechanism. Model weights are downloaded from the original provider and are not redistributed in the repository.
