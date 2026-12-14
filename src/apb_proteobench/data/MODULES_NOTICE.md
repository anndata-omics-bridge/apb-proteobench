# ProteoBench module settings

The original eleven documents derive from ProteoBench revision `b69dbaa89be332d644e37e3ff225994aab5947df`. The two active low-input modules derive from [revision ef4bb8e0](https://github.com/Proteobench/ProteoBench/tree/ef4bb8e0810c52ad1ea9a1557a43327123627642/proteobench/io/parsing/io_parse_settings/Quant/lfq/DIA/ion). All are distributed under the Apache License 2.0.

For each active low-input module, the SDRF uses the instrument-specific condition and run maps from `parse_settings_diann.toml` and the raw filenames from RUB. The HYE percentages follow APB’s standard HYE convention to encode the upstream ratios. The module classes set the default observation cutoff to six and the maximum to twelve.

| Packaged name | ProteoBench source path below `proteobench/io/parsing/io_parse_settings/` | Status |
| --- | --- | --- |
| `dda_astral` | `Quant/lfq/DDA/ion/Astral/module_settings.toml` | Supported |
| `dda_peptidoform` | `Quant/lfq/DDA/peptidoform/module_settings.toml` | Supported |
| `dda_qexactive` | `Quant/lfq/DDA/ion/QExactive/module_settings.toml` | Supported |
| `dia_aif` | `Quant/lfq/DIA/ion/AIF/module_settings.toml` | Supported |
| `dia_astral` | `Quant/lfq/DIA/ion/Astral/module_settings.toml` | Supported |
| `dia_diapasef` | `Quant/lfq/DIA/ion/diaPASEF/module_settings.toml` | Supported |
| `dia_astral_lowinput` | `Quant/lfq/DIA/ion/Astral_lowinput/module_settings.toml` | Supported |
| `dia_timstof_lowinput` | `Quant/lfq/DIA/ion/timsTOF_lowinput/module_settings.toml` | Supported |
| `dia_singlecell` | `Quant/lfq/DIA/ion/lowinput/module_settings.toml` | Supported |
| `dia_zenotof` | `Quant/lfq/DIA/ion/ZenoTOF/module_settings.toml` | Supported |
| `dia_plasma` | `Quant/lfq/DIA/ion/plasma/module_settings.toml` | Supported |
| `denovo_dda_hcd` | `denovo/DDA/HCD/module_settings.toml` | Packaged; schema unsupported |
| `entrapment_dia_astral` | `entrapment/DIA/ion/Astral/module_settings.toml` | Supported by the entrapment scorer |

On 2026-10-02 the eight supported documents were reshaped for APB: their `[[samples]]` design and species quantities moved into an adjacent `<name>.sdrf.tsv`, species ratios are computed from those quantities, and the TOML keeps the scoring settings plus `[run_aliases]`. Instrument, acquisition, enzyme and mixture facts in the SDRFs come from the ProteoBench module documentation, PRIDE PXD028735, PXD049412 and PXD070049, and the PSI-MS ontology. `dia_plasma` followed on 2026-10-02: its SDRF records PYE9 of Distler et al., Nat. Commun. 2025 (jPOST JPST003358), with instrument, load, enzyme and mixture taken from that paper's Supplementary Information; its HYE FASTA URL follows the current upstream module settings. `entrapment_dia_astral` gained an SDRF for its three 50 ng K562 runs on an Orbitrap Astral (ProteoBench module documentation); its TOML drops the upstream `mapping_file`, because APB derives pairs from the entrapment FASTA, and otherwise stays the upstream copy. `denovo_dda_hcd` remains an unchanged upstream copy.

On 2026-10-21 `dia_plasma` gained the APB-only `[general]` key `abundance_normalization = "none"`: upstream scores DIA-NN's un-normalized `Precursor.Quantity` in this module, and APB finds each software's un-normalized layer through apb-catalog's `abundance` set instead of a layer name per software.

On 2026-10-26 every module's `[general]` `level = "ion"` became `"peptidoform_ion"`, APB2's name for that level; upstream keeps `ion`.

Upstream project: <https://github.com/Proteobench/ProteoBench>
