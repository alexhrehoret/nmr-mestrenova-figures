# nmr-mestrenova-figures

Turns processed Bruker NMR data into Supporting Information figures that look like MestReNova exports, and checks the peak list of the Experimental section against the spectrum while doing so.

It works as a standalone Python tool and as a [Claude Code](https://claude.com/claude-code) skill (`SKILL.md`).

## The problem

Preparing the NMR part of an SI is slow and error-prone: every spectrum has to be re-opened in MestReNova, labelled, integrated and zoomed by hand, and the peak list in the Experimental section is typed separately. Typos in δ, J values that no longer match the spectrum, a list referenced to a different solvent value, or a figure made from the wrong FID usually go unnoticed until a reviewer finds them.

## The approach

You write a short **YAML sheet** per figure (experiment folder, structure, peak list). The tool then:

1. **Prechecks** the data before drawing anything: nucleus, solvent and frequency against `acqus`, the number of H in the list against the structure, multiplicities and J against the actual lines, and uniform referencing offsets. If the result would not be acceptable, it stops and says why.
2. **Draws the figure** in the MestReNova style (maroon trace, blue shift labels, green integrals, grey solvent label; Tahoma font) as a 600 dpi PNG, a PDF and a 1x PNG.
3. **Makes zooms** with a broken (//) axis for complex multiplets and overlapping regions.
4. **Writes a report** (`…_report.md`) with what matches and what does not: multiplicities, J, integrals, impurities, unexplained peaks, the measured list in MestReNova format ready to paste, and a draft caption.

It does **not** predict chemical shifts: predictors depend too much on how the molecule is drawn. The list comes from you; the tool checks it.

2D spectra (HSQC, edited HSQC, COSY, HMBC) are also supported: contour plot with 1D traces on the edges and a table of cross peaks matched to the ¹H/¹³C lists.

## Requirements

- Bruker experiment already processed in TopSpin (phase, baseline, `pdata/1/1r`; `2rr` for 2D).
- The structure as a ChemDraw `.cdxml` or a SMILES (optional, but needed for the H-count check).
- The peak list in MestReNova format.
- Python 3.10+ with `numpy`, `scipy`, `matplotlib`, `pyyaml` and `rdkit`:

```bash
conda env create -f environment.yml      # creates the «nmr» environment
# or
pip install -r requirements.txt
```

Tahoma is used if available (it ships with macOS and Windows); otherwise the figures fall back to DejaVu Sans.

## Usage

```bash
S=path/to/nmr-mestrenova-figures/scripts

# 1) Create a sheet from the experiment (nucleus and solvent are read from acqus)
python $S/nmr.py new path/to/experiment/1 -o sheet_S12.yaml

# 2) Edit the sheet: name, figure, structure and peak list (see below)

# 3) Run
python $S/nmr.py sheet_S12.yaml                   # precheck + figures + report
python $S/nmr.py sheet_S12.yaml --precheck-only   # diagnosis only, no figures
```

Output goes to the sheet's `output` folder (default `output/`): `S12_1H.png`, `S12_1H_zoom1.png`, `S12_1H_report.md`, etc. The exit code is 2 when the precheck fails.

If the data folder contains `acqu2s`, the sheet is treated as a 2D spectrum (see [2D spectra](#2d-spectra)).

## The sheet

A sheet is a YAML file holding **every decision behind one figure**, stored next to the data. It lets you fix one detail (say, a zoom window) and re-run without redoing the rest, and it records which FID, list and structure each figure comes from.

Commented template: [`templates/sheet_template.yaml`](templates/sheet_template.yaml).

| Field | Required | Meaning |
|---|---|---|
| `name`, `figure` | yes | Compound and figure number; used for file names and the caption |
| `data` | yes | Experiment folder, relative to the sheet |
| `procno` | no (1) | Processing number (`pdata/N`) |
| `nucleus`, `solvent` | no | Read from acqus; if given, they are checked |
| `caption_temperature` | no | Temperature stated in the caption; compared with acqus |
| `structure` | yes | `cdxml` + `formula`, or `smiles`; `none` lets it run with a warning |
| `peak_list` | yes | The list as written in the Experimental (format below) |
| `integrals.mode` | no (`auto`) | `auto`: integrated automatically; `copy`: regions and values from an existing figure |
| `integrals.reference` | no | δ of a signal that fixes the H count; `total` = the sum of all regions is set to the H of the list (large molecules with broad signals); empty = robust fit |
| `zooms` | no (`auto`) | `auto`, `no`, or a list of panels: `[[[5.30, 5.10], [4.90, 4.55]]]` |
| `labels_in_zooms` | no (`false`) | SI zooms usually carry no labels |
| `axis` | no (`auto`) | `[hi, lo]`, e.g. `[8.5, 0.0]` |
| `measured_reference` | no | If calibration fails: δ at which the solvent appears in the data |
| `smooth_baseline` | no | Window in ppm (¹³C: ~12) for an extra smooth baseline, for wavy processing |
| `extra_impurities` | no | Your own impurities: `[{name: TBAF, 1H: [3.20, 1.60]}]` |
| `tolerances` | no | `J_hz` (1.5), `search_ppm` (0.015), `c13_ppm` (0.12) |
| `override` | no (`false`) | `true` = continue even if the precheck says FAIL |
| `output` | no (`output`) | Output folder |

Advanced fields, for difficult spectra:

| Field | Nucleus | Meaning |
|---|---|---|
| `exclude_peaks` | ¹H | δ of sharp peaks that are not from the compound even though they fall inside a signal (e.g. a ¹³C satellite of undeuterated DMSO) |
| `fixed_center` | ¹H | δ of broad signals whose label goes at the list value (e.g. read from the HSQC) |
| `fixed_region` | ¹H | `{δ: [high, low]}` integrates that range with a local baseline; `{δ: no}` does not integrate it |
| `weak` | ¹³C | A list of δ, e.g. `[121.3, 66.4]`, labelled even below S/N 4 (local maximum, raw or smoothed at 40 Hz). Check first that the signal is real (HSQC, an analogue…) |
| `list_offset` | ¹³C | Uniform offset of the list relative to the spectrum, subtracted only for matching |

> Sheets written with the original Spanish keys (`nombre`, `datos`, `lista`, `integrales: {modo: copiar}`…) are still accepted.

### Peak list format

MestReNova's, which is the usual one in an Experimental section:

```
¹H NMR (400 MHz, CDCl₃) δ 7.94 (d, J = 8.9 Hz, 2H, H-2,6), 6.93 (d, J = 8.9 Hz, 2H, H-3,5), 3.87 (s, 3H, OCH₃), 2.56 (s, 3H, COCH₃).
¹³C NMR (101 MHz, CDCl₃) δ 196.8 (C=O), 163.5, 130.6, 130.3, 113.7, 55.5 (OCH₃), 26.4 (COCH₃).
```

- J values follow the order of the multiplicity: in `dt, J = 14.6, 4.1 Hz`, 14.6 is the d and 4.1 the t.
- Text after the number of H is the **assignment**. If missing, the report flags it.
- `m`, `br s` or a range (`5.27–5.14`) get a single label, on their tallest peak.

## What it checks and how to read the report

**Verdict:** `PASS`, `PASS WITH WARNINGS` or `FAIL`. It fails when nucleus, solvent or frequency do not match; when the list does not add up to the H of the structure (beyond exchangeable H); when there are more signals than environments; when more than 25 % of the signals are missing or do not match; or, in ¹³C, when the whole list is shifted relative to the spectrum.

| Section | Content |
|---|---|
| Metadata | acqus, sheet and list side by side: nucleus, solvent, MHz, temperature, NS, pulse program, date |
| Spectrum quality | Calibration correction applied, solvent line width and S/N |
| Structure vs list | Total H, exchangeable H and environments expected by symmetry vs those in the list |
| Signals | For each signal: measured δ, measured J, lines found, measured nH, assignment and status |
| Integration | Region, theoretical, measured, deviation and what lies inside (impurities, solvent) |
| Second order | Pairs with a common J and Δν/J < 5: the first-order d or dd is not exact |
| Impurities | Those of Fulmer 2010 for the solvent: «probable» if all their free lines appear |
| Unexplained peaks | What lies outside the list, grouped, with ¹³C satellites identified |
| MestReNova list | The list with measured values, ready to paste, and the original list for comparison |
| Zooms | Which panels were made and why |

Flags worth reviewing:

- **`CHECK: rounds to …`**: the measured δ rounds differently from the list. Either a typo in the list or a calibration change; the author decides.
- **`MISMATCH`**: the lines do not fit the declared multiplicity and J. The signal is labelled only on its tallest peak.
- **`deviates`**: the integral departs from theory by more than max(15 %, 0.3 H).

## Criteria (to avoid surprises)

- **Calibration:** residual solvent at its table value (CDCl₃ 7.26/77.16, DMSO-d₆ 2.50/39.52…). In ¹³C the central line of the solvent multiplet is used. The correction applied is reported.
- **Multiplicity:** first-order lines are searched with the J of the list (±1.5 Hz per line; the centre may move ±0.015 ppm). Intense, similar lines are preferred, so a small neighbouring line is not accepted. Lines closer than 2.1 Hz count as one.
- **Automatic integrals:** each region starts from the lines of its signal and widens to the baseline or a valley, at most 10 Hz more (0.05 ppm for an m without a range). Touching regions are integrated together. Normalization is the median of nH/area over single-signal regions with nothing else inside. A region containing the solvent is integrated without it.
- **Copied integrals:** for figures already made in MestReNova, the author's integrals are kept, with the automatic ones over the same regions shown alongside as a check.
- **Automatic zooms:** multiplets with four or more lines, m and shared integrals, grouped into broken-axis panels (at most five windows and 1.2 ppm in total).
- **Symmetry:** computed on the molecular graph without bond orders, so resonance-equivalent halves (e.g. a BODIPY drawn with N⁺=C / N–B⁻) count as equivalent.
- **Residual H₂O:** if the water is taller than every compound peak, the signal containing it is not integrated or labelled on the water, and the water is labelled in grey. Ranged signals next to the water are integrated over the declared range, subtracting the tail.
- **br d with J:** treated as a d (two labels, measured centre and J); br s and br m get one label.
- **Undeuterated DMSO:** in samples precipitated from DMSO, the tallest peak near 2.5 ppm may be DMSO (2.54), not DMSO-d₅; set `measured_reference` to the DMSO-d₅ peak and list DMSO in `extra_impurities`.
- **Large molecules with broad signals and short D1:** use `integrals.reference: total`; for ¹³C, `smooth_baseline: 12` (4–8 ppm eats broad groups). When aromatic signals integrate ~10–15 % low, the report explains it as a short D1, not missing protons.

## 2D spectra

If the `data` folder contains `acqu2s`, the 2D path is used. Minimal sheet:

```yaml
name: Compound
figure: S-HSQC
data: ../nmr/compound/6                 # the 2D experiment
projection_f2: ../nmr/compound/1        # ¹H 1D for the top edge (optional)
projection_f1: ../nmr/compound/2        # ¹³C (or ¹H for COSY) for the left edge (optional)
axis_2d: [[8.3, 1.0], [165.0, 10.0]]    # [[f2 high, low], [f1 high, low]]
phase_f2: auto           # optional: re-phase F2 using 2ir if TopSpin left it dephased; or [ph0, ph1]
levels: {n: 8, base_sigma: 10, base_rel: 0.04, factor: 1.6, peak_rel: 0.06}   # optional
measured_reference_2d: [7.274, 77.08]   # optional: solvent cross peak, by hand
peak_list_1H: |  ...     # optional: matches each cross peak to the list
peak_list_13C: | ...
output: output
```

- Calibration: for HSQC/HMBC with both lists, internal calibration against the lists (the f2/f1 offset that matches the most intense cross peaks); otherwise the solvent cross peak. In CDCl₃ that cross peak is often a t1-noise streak, which is why the lists are preferred. In DMSO the cross peak is that of CHD₂, at 39.82 ppm, not 39.52. Set `calibration_2d: solvent` to disable the internal calibration.
- Positive contours in red and negative in blue; in an edited HSQC the CH₂ appear in blue. If aromatic CH come out negative, the global sign is inverted and the report says so.
- Without `projection_*`, the «skyline» projection of the 2D is drawn.
- Cross peaks are picked as local maxima (5×5 points), so touching cross peaks are listed separately.
- The report lists cross peaks (δH, δC, sign, S/N, list signal and assignment) and the ¹H signals without a cross peak.
- **Check the image**: if each cross peak shows red and blue lobes together, the 2D is badly phased in F2. `phase_f2: auto` helps, but for an SI it is better to re-phase in TopSpin or MestReNova.
- COSY in magnitude mode is drawn all in red.

## Troubleshooting

| Symptom | What to do |
|---|---|
| «There is no C… molecule» | The `.cdxml` has several molecules: copy the exact formula from the list printed in the error |
| «the list seems referenced with a uniform offset…» | The list was measured with another reference: fix it or set `measured_reference` |
| Half of the signals are MISSING | Is it the right FID? Check date and NS under Metadata |
| Integral of an m far too high | It probably swallowed a neighbouring impurity: fix the regions with `mode: copy` |
| Many integrals deviate in a very large molecule | `integrals.reference: total` |
| The figure looks flattened | A huge peak (water, solvent) is within the scale: adjust `axis` |
| Wrong formula from a structure drawn with text abbreviations | The precheck catches it through the H count. Draw the full structure or use a SMILES |

## Validation

Tested on ¹H, ¹³C and 2D spectra from an ongoing project. On a 29-region ¹H spectrum, the automatic integration over the author's MestReNova regions reproduced the hand-made values within ±0.1 H in 27 of 29 regions; the automatic zooms reproduced the author's hand-made panel; and it found a doublet listed as 7.95 (J = 8.1 Hz) that is actually at 7.935 (J = 8.4 Hz). On a ¹³C spectrum it stopped with FAIL after detecting a uniform offset between list and spectrum.

## Using it with Claude Code

Install it as a plugin (Claude Code 2.1.275 or later):

```
/plugin install nmr-mestrenova-figures --marketplace alexhrehoret/nmr-mestrenova-figures
```

On older versions, add the marketplace first:

```
/plugin marketplace add alexhrehoret/nmr-mestrenova-figures
/plugin install nmr-mestrenova-figures@nmr-mestrenova-figures
```

Or, without the plugin system, clone it into your skills folder (use one method, not both):

```bash
git clone https://github.com/alexhrehoret/nmr-mestrenova-figures ~/.claude/skills/nmr-mestrenova-figures
```

Claude then follows `SKILL.md`: precheck first, stop and explain on FAIL, run, read the report, and show the figure with every warning summarized. You still need the Python environment from [Requirements](#requirements). Personal notes (paths, project-specific lessons) can go in a `LOCAL_NOTES.md` next to `SKILL.md`; it is git-ignored and Claude reads it if present (with the cloned install).

## Stack

- `numpy`, `scipy`: peak picking, baseline, integration
- `matplotlib`: figures
- `rdkit`: structure, symmetry and H counting
- `pyyaml`: sheets

## Repository structure

```
README.md                    this file
SKILL.md                     instructions for Claude Code
.claude-plugin/              plugin and marketplace manifests
templates/sheet_template.yaml
scripts/
├── nmr.py                   main program (new | sheet)
├── nmr2d.py                 2D spectra (HSQC, edited HSQC, COSY, HMBC)
├── bruker1d.py              Bruker pdata reader (1D and 2D)
├── peaklist.py              read and write MestReNova-format peak lists
├── structure.py             H, C, environments and symmetry from .cdxml or SMILES (RDKit)
├── analysis.py              calibration, multiplets, integrals, impurities, verdict
├── impurities.py            Fulmer 2010 table per solvent
└── figure.py                drawing in the measured MestReNova style
environment.yml / requirements.txt
```

## References

Fulmer, G. R.; Miller, A. J. M.; Sherden, N. H.; Gottlieb, H. E.; Nudelman, A.; Stoltz, B. M.; Bercaw, J. E.; Goldberg, K. I. NMR Chemical Shifts of Trace Impurities: Common Laboratory Solvents, Organics, and Gases in Deuterated Solvents Relevant to the Organometallic Chemist. *Organometallics* **2010**, *29*, 2176–2179. doi:10.1021/om100106e

MestReNova is a product of Mestrelab Research; this project is not affiliated with it and only reproduces the visual style of its exports.

## License

MIT
