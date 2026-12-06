# Energy accounting of the metal coordination terms

Vina-Ion-Metal 1.1

This document is the mathematical audit of how the metal coordination energy
enters the final AutoDock Vina score, including the correction of the
cancellation bug found in VinaMetal / Vina-Ion-Metal 1.0. The identities below
are pinned by `tests/energy_accounting_test.cpp`.

## 1. The Vina score decomposition (unchanged upstream structure)

`Vina::score()` (src/lib/vina.cpp) reports

```
total = inter + intra - unbound + torsion
```

with

```
all_grids = grid/non_cache::eval()          # ligand & flex  vs rigid receptor
flex_grids = grid/non_cache::eval_intra()   # flex           vs rigid receptor
lig_grids  = all_grids - flex_grids         # ligand         vs rigid receptor
inter = lig_grids + inter_pairs             # + ligand-flex pairs
intra = flex_grids + intra_pairs + lig_intra
unbound = eval_intramolecular = lig_intra + eval_intra(...) + intra_pairs
```

so the final affinity is, by construction of the upstream model,

```
total = lig_grids + inter_pairs + torsion
```

Everything the metal model contributes must therefore live inside
`lig_grids` (the Ligand-Receptor term) in order to appear in the final score
exactly once.

## 2. The 1.0 bug: full metal term in both quantities

In 1.0, `cache::eval()`, `cache::eval_intra()`, `non_cache::eval()` and
`non_cache::eval_intra()` all appended the SAME full metal term
`metal_scoring::eval(m, ...)` evaluated over ALL movable donors (ligand +
flex). Consequences:

1. `lig_grids = all_grids - flex_grids` subtracted the metal term away: the
   ligand-metal coordination energy never reached `inter`.
2. The same full term entered `eval_intramolecular` (the unbound reference)
   through `ig.eval_intra()`, so `intra` and `unbound` both carried it and it
   cancelled again in `total`.
3. The metal energy appeared as a phantom "Flex - Receptor" component even
   for receptors without flexible residues.

Net effect: the search/optimizer used the metal potential (through
`model::eval_deriv`), but the reported "Estimated Free Energy of Binding"
contained exactly ZERO metal coordination energy. Empirical demonstration on
the bundled GlfT2 example (score_only of the same pose):

| quantity                     | 1.0 metals ON | 1.0 metals OFF |
|------------------------------|---------------|----------------|
| Estimated Free Energy        | 2.844         | 2.820         |
| Ligand - Receptor            | 4.258         | 4.221         |
| "Flex - Receptor" (no flex!)| -0.014        | 0.000         |
| Unbound                      | -0.606        | -0.592         |

The ON/OFF difference (0.024) is only the map-exclusion side effect, not the
metal term; the -0.014 metal energy masquerades as flex-receptor energy and
cancels between intra (-0.606) and unbound (-0.606).

## 3. The correction: donor-subset evaluation

`metal_scoring::eval(m, forces, subset)` now takes a donor subset:

* `ALL_DONORS`  - ligand + flexible side-chain donors (+ rigid receptor
  donors of the sphere): the bound-state site energy. Used by `eval()` /
  `eval_deriv()` (the search cost function and optimization, with gradients).
* `FLEX_DONORS` - flexible side-chain donors only (+ rigid receptor donors):
  the receptor-side reference, i.e. the metal-site energy WITHOUT the ligand.
  Used by `eval_intra()`.

With this,

```
lig_grids = [conv(ligand) + metal(ALL)] - [conv(flex) + metal(FLEX)]
          = conv(ligand) + [metal(ALL) - metal(FLEX)]
```

and `metal(ALL) - metal(FLEX)` is the change of the metal-site energy when the
ligand binds - a thermodynamically meaningful attribution. The unbound
reference keeps `metal(FLEX)` only (the ligand is absent in the unbound state
by definition), so:

```
total = inter + intra - unbound
      = conv(lig) + [metal(ALL) - metal(FLEX)] + inter_pairs + torsion
```

The ligand-metal coordination energy appears exactly once, inside the
Ligand-Receptor component. This holds with AND without flexible residues,
and the conventional Vina terms are untouched (the extension-only rule).

## 4. Double counting control (unchanged in intent, verified)

Parametrized metal ions are excluded from the donor-type affinity maps
(`cache::populate`), so the standard Vina pair potential does not evaluate the
metal-donor pairs when metal scoring is active; the specialized potential
replaces them. The identities verified by the regression test are therefore:

```
lig_grids = [lig_grids_conventional - conv_metal_pairs] + metal_ligand
unbound   = [unbound_conventional  - conv_metal_pairs_flex] + metal_flex
total     = [total_conventional    - conv_metal_pairs] + metal_ligand
```

(the per-atom curl of repulsive contacts introduces a bounded ~1e-2 artifact
when the pair leaves the per-atom sum; see the test comments).

## 5. Position of each metal term in the reported score

| term                            | where it appears            | gradients |
|---------------------------------|-----------------------------|-----------|
| pair vdW (movable donor x ion)  | lig_grids (Ligand-Receptor) | yes       |
| CN penalty (site-level count)   | lig_grids, via the ALL-FLEX difference | yes |
| geometry bonus (sphere angles)  | lig_grids, via the ALL-FLEX difference | yes |
| rigid donor x ion pair energy   | constant of the receptor: excluded (cancels everywhere) | n/a |
| rigid-rigid angles               | constant: excluded          | n/a       |
| flex donor metal energy         | flex_grids (intra AND unbound: cancels in total) | yes |

## 6. Complete coordination sphere (1.1)

The CN count and the geometry term now see the COMPLETE donor set:

* rigid receptor donors (protein side chains, retained waters, cofactor
  phosphate oxygens such as those of UDP/UDP-Gal) enter the count exactly
  (they cannot move) and enter the angles at full weight;
* the geometry bonus covers rigid x movable angles (the ligand donor must sit
  at a proper angle relative to the protein donors) and movable x movable
  angles;
* the geometry bonus is normalized by the number of ideal angles of the
  preferred geometry, C(ideal_cn, 2), so it measures the fraction of the
  ideal angle set satisfied and stays bounded near `geom_bonus_max` per site.
  A raw per-pair sum would grow without bound with donor count and reward
  stuffing donors into the shell against the CN penalty.

## 7. What to check when modifying the metal path

`tests/energy_accounting_test.cpp` asserts the three identities above on
three fixtures (rigid receptor; complete rigid sphere with Asp/water/His-N
donors; receptor + flexible coordinating His). If a change to
`cache.cpp`, `non_cache.cpp`, `model.cpp::eval_intramolecular` or
`metal_scoring.cpp` breaks the final-score attribution of the metal term,
this test fails before anything reaches a thesis table.

## 8. Weighted vs unweighted reporting (1.1.2, defect D2)

The metal energy actually INCLUDED in the affinity uses the active weights
(`--weight_metal_vdw` / `--weight_metal_cn` / `--weight_metal_geom`, default
1.2 / 0.5 / 1.0). Every report layer now distinguishes the two views:

* the INCLUDED value is `metal(ALL) - metal(FLEX)` with the active weights
  (`metal_scoring::eval`, i.e. `Vina::metal_ligand_contribution()`); the
  per-term components printed as included are `w_t * (e_t(ALL) - e_t(FLEX))`,
  and because `eval` is linear in the weights across terms these weighted
  components sum EXACTLY to the included contribution;
* `eval_breakdown()` returns the per-term values with UNIT weights
  (unweighted): pure geometry/chemistry quantities that do not depend on the
  scoring weights; reported as an informative line/node;
* the three report layers that expose the components (`show_score`,
  the `REMARK VIM METAL` line of the pose files, and the interaction-profile
  JSON `energies` node) all print the WEIGHTED components (sum == included
  total), the unweighted values as informative, and the active weights.

The 1.1.0/1.1.1 defect: the printed "Metal coordination" header and the
REMARK components were the UNWEIGHTED sum, so they disagreed with the energy
actually included (demonstrated on 4FIY, crystal UDP pose: -0.429 printed vs
-0.503 included with the default weights). `tests/test_final_score_metal.py`
checks (5)-(8) pin the coherence: weighted components sum to the header/total
in all three layers, the weights line follows the CLI, and the unweighted
values are invariant under weight changes (they must not move when only the
scoring weights change).

## 9. Potential continuity and capped-regime derivative (1.1.3, defects D3 + D4)

Two mathematical-consistency properties of the metal terms were corrected in
1.1.3 (phase F3):

**Shell-boundary continuity (D3).** The movable donors of the CN and geometry
terms are sigmoid-weighted, but their shell membership ends with a HARD
boundary at `cn_cutoff`: whatever weight the sigmoid still carries at the
boundary becomes an energy jump when a donor crosses it. The midpoint is
now `r_mid = cn_cutoff − 7·sigma` (sigma = 0.15 A unchanged), i.e.
`s(cn_cutoff) ~ 9.1e-4`, so the crossing discontinuity is measured < 1e-3
kcal/mol in the default LENIENT mode (fixture: 5.1e-4). The 1.1.0–1.1.2
midpoint (`cutoff − 1.5·sigma`) left `s(cutoff) ~ 0.18` and jumped ~2.6e-2
kcal/mol on the same fixture. The functions `metal_cn_shell_r_mid` /
`metal_cn_shell_weight` (metal_scoring) are the ONLY definition — the engine
and the interaction profile share them (the constants were previously
duplicated in interaction_profile.cpp). Energy-scale consequence: donors at
typical coordination distances now count less (Mn–O at 2.15 A: s ~ 0.34
instead of ~0.99), shrinking the CN/geometry terms (see
docs/LIMITATIONS.md #6); the F6 calibration benchmark must cover the changed
scale.

**Capped pair potential derivative (D4).** `metal_pair_energy` returns
`min(e, metal_pair_cap)` (cap = 1e5, AD4-style). Its derivative
`metal_pair_energy_deriv` now returns exactly 0 in the capped regime
(`e >= cap`, i.e. extreme overlap `r << d0`): the derivative of the capped
potential, the AD4 lookup-table convention. The pre-1.1.3 derivative ignored
the cap and kept growing as `(12·epsij/r)·(d0/r)^12` (at r = 0.6 A:
analytic ~ −1.7e7 while the energy was flat at the cap), an energy/gradient
inconsistency that corrupted the BFGS forces. The cap crossing itself keeps
the C0 kink the AD4 tables carry (documented).

## 10. Per-donor-class target distances reach the ligand donors (1.1.4, defect D5)

**Where classes enter the energy.** The target distance `d0` of the metal–donor
pair potential is resolved by `metal_scoring::donor_target_distance`: the
site profile's per-donor-class override (`d_carboxylate_O`, `d_phosphate_O`,
`d_hydroxyl_O`, `d_carbonyl_O`, `d_imidazole_N`, `d_thiol_S`, `d_water_O`;
`--metal_profile`) takes precedence over the element-level Harding distances
(`d_N`/`d_O`/`d_S`), and everything else falls back to the element level.
The potential itself is unchanged — only the position of its minimum follows
the class.

**What 1.1.0–1.1.3 missed.** The mechanism existed, but the LIGAND donors
never carried a class finer than "other_O / other_N / thiol_S" (element +
bond connectivity), so a per-class distance in a site profile reached only the
rigid receptor donors: the acetate/phosphate/imidazole donors of a ligand
were scored with the element default no matter what the profile said.

**1.1.4.** `parse_pdbqt` recovers the Meeko `REMARK SMILES` +
`REMARK SMILES IDX` records of the ligand PDBQT (pairs of 1-based SMILES atom
index and PDBQT atom serial, resolved to the ligand's atoms through its
context), `ligand_smiles.{h,cpp}` parses the SMILES into the heavy-atom graph
(element, aromaticity, bond orders, rings) and `build_cache` classifies the
ligand coordination donors from that graph. The mapping is validated per atom
against the PDBQT records (element agreement); a missing record, an
unparseable SMILES or a disagreement disables the graph for that ligand with a
warning and the donor chemistry falls back to the element level — the
per-class distances then stop at the rigid donors again (safe, never wrong).
Flexible side chains classify through their own PDBQT residue records
(flexible Asp OD1/OD2 = carboxylate-O), so their classes match the rigid-side
chemistry of the same residue.

**Verification.** `tests/test_donor_chemistry.py` re-implements the AD4 12-6
pair potential independently and checks the reported `pair_vdw` against it to
< 1e-9 kcal/mol for every fixture, with the class distance when the profile
sets one and the element distance otherwise; the difference between the two
runs enters the reported affinity exactly once. Without `REMARK SMILES`
records the same fixtures fall back to the element level and the class
distances no longer affect the energy — the fallback is the pre-1.1.4
behavior, now explicit and reported (`donor_class_source` in the interaction
profile: `smiles_graph` / `flex_record` / `fallback_element`, plus the
`ligand_chemistry` node with the SMILES and the active/fallback status).

## 11. Coordination-number policy and the explicit ligand CN target (1.1.5, defect D6)

**LENIENT (default) vs STRICT (`--metal_cn_strict`).** Term (b) of the metal
energy penalizes deviations of the site coordination count from its target:

- **LENIENT (default):** only OVER-coordination is penalized, through the
  C-infinity hinge `h(dev) = ½(dev + √(dev² + δ²))`. Under-coordination —
  including the complete absence of ligand coordination — is NOT penalized:
  a pose that binds without coordinating the metal stays a valid outcome of
  the search, which is exactly the representation the project requires
  (direct coordination / water-mediated / second-sphere / no metal binding
  must all be reachable).
- **STRICT (opt-in):** any deviation `dev²` is penalized, including
  under-coordination. This is a user decision (`--metal_cn_strict`), not a
  physically calibrated requirement, and it changes the energy scale of the
  term (it also enters the site-total semantics below).

**The automatic target (site-total semantics).** By default the deviation is
that of the COMPLETE site count: `(rigid donors + smooth movable count) −
ideal_cn`. The ligand contribution is then `E(site with ligand) − E(site
without ligand)` through the ALL/FLEX donor-subtract (section 2), so an
under-coordinated empty site can make the ligand contribution negative in
STRICT mode (the ligand partially fills a vacancy). This is the documented
behavior of the default path and it is unchanged since 1.1.

**The explicit ligand CN target (per-site `ligand_cn_target` in
`--metal_profile`).** When a site profile states the expected LIGAND
coordination number directly, the deviation scored is that of the LIGAND
donors ONLY: `Σ sigmoid(r_ligand) − ligand_cn_target`. **1.1.5 (D6 fix):**
pre-1.1.5 counted every movable donor of the shell (ligand + flexible
side-chain donors) against that target in the ALL evaluation, and penalized
the FLEX reference against the ligand-specific target with the ligand absent
— so a flexible Asp inside the shell filled/depleted a target defined for
the ligand, and the attributed term was a difference of squares rather than
the ligand's own deviation. In 1.1.5 the FLEX reference scores NO ligand-CN
deviation for such sites, hence

    E_ligand(CN, explicit) = w_cn · penalty(Σ_ligand sigmoid(r) − target)

exactly once, independent of the flexible donors (verified to 1e-9 against
the closed form in `tests/test_taxonomy_geometry.py`, which also proves the
term identical with and without a flexible Asp in the shell). The site
occupancy continues to be REPORTED (console `report_cn_targets` and the
`site_occupancy` node), not scored. No bundled profile sets an explicit
`ligand_cn_target ≥ 0`, so default-path energies are unchanged.

**The interaction profile exposes the policy** (`metal_cn_policy` node:
mode + both semantics + the explicit-target sites) and the console report
prints one line per explicit-target site stating that only LIGAND donors
count toward it.

## 12. Ion-level per-class target distances for Mn2+ and the oxidation notice (1.1.6, F6)

**Class targets become a property of the ion table.** Until 1.1.5 the
per-donor-class target distances existed ONLY as per-site overrides of
`--metal_profile` (`d_carboxylate_O` ... `d_thiol_S`); anything without a
profile used the element-level means (`d_N`/`d_O`/`d_S`). 1.1.6 adds a
`d_class[7]` field to the built-in ion table, populated **only for Mn2+**
and with an experimentally derived, verifiable source:

| class | target (A) | MESPEUS 2024 contacts behind it |
|---|---:|---:|
| carboxylate_O | 2.15 | 32 034 |
| imidazole_N | 2.21 | 13 635 |
| water_O | 2.19 | 16 863 |
| phosphate_O | 2.15 | ~2 000 (ligand O donors) |
| hydroxyl_O | 2.17 | 497 |
| carbonyl_O | 2.15 | 1 242 (side-chain amide) |
| thiol_S | 2.35 | 358+ |

Provenance chain (full audit in `docs/F6_CALIBRACION.md` section 1): the
values are the target distances applied by the MESPEUS 2024 database (Lin
et al., NAR 52:D483), recovered from the public database dump
(`metal_sites.tar.gz`, `target = observed − reported difference`;
reproducible with `scripts/f6_mn_stats.py`); the target-distance lineage
is Harding's Acta Cryst. D62 (2006) 678-682 revised tables (the primary
papers could not be retrieved in open form from this environment — IUCr
behind Cloudflare — which is documented as a limitation). Corroborated by
the CSD bimodal table of CheckMyMetal (Zheng et al. 2017, PMC5349434:
the long modes of Mn—OC 2.19 / Mn—OH2 2.19 / Mn—N 2.29 correspond to
Mn2+) and by the high-resolution observed means (<= 1.25 A: water 2.230
n=699, carboxylate 2.161 n=471, imidazole 2.213 n=307). NO value was
invented: every other ion keeps `d_class = -1` (element level), and any
class without backing falls back to the element level by construction.

**Precedence is unchanged and now three-layer:** site profile override >
ion-level class default > element-level mean. `build_cache` seeds
`site.d_class` from the ion table and lets profile values win per class
(`metal_scoring.cpp`), so `donor_target_distance` still resolves in one
place. `--metal_params` exposes the seven `d_*` keys as per-ion overrides
of the built-in table (`metal_parameters.cpp`).

**Energetic effect.** Rigid receptor donors are not pair donors (only
ligand and flex donors enter the pair vdW term), so the class table moves
energy only for movable donors whose class target differs from the element
mean: for Mn2+ that is water +0.04, imidazole +0.01, hydroxyl +0.02 and
thiol −0.10 A (carboxylate/phosphate/carbonyl stay at 2.15). The 4FIY
crystal pose is bit-identical (its ligand donors are phosphate_O at 2.15 ==
the element value; energies node −0.44133479313446611, delta 0.0), and the
class table is verified by `tests/test_f6_class_targets.py` (34 checks:
class targets reported by the taxonomy evidence, coordination_favored at
the class distance, profile/metal_params precedence, rigid-water pair
inertness with CN/geometry shaping by design, F2 identity in every run;
inverse validation: pre-F6 code fails the class-target checks).

**Oxidation-state notice (spec 8.5).** `check_receptor_metals()` now
prints, for every receptor with Mn, an explicit NOTE that a PDB 'MN'
record does not encode the oxidation state and the built-in Mn2+
parametrization (+2 assumed) is in use; `--metal_oxidation Mn=2` makes the
assumption explicit (no NOTE), and a declared state without a parametrized
entry (e.g. Mn=3) warns and keeps the built-in Mn2+ entry. Other ions
keep their existing behavior (multi-entry elements such as Fe already
warned since audit #7).
