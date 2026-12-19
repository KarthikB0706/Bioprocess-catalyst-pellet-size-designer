# Bioprocess-catalyst-pellet-size-designer
# Pellet Size Designer

A MATLAB app that finds the largest spherical immobilised-enzyme pellet that still
uses the enzyme well. For each enzyme-substrate system you enter, it returns the
pellet diameter that meets two design targets:

1. **Effectiveness factor** η ≥ target (default 0.95): the pellet delivers at least
   this share of the enzyme's full activity.
2. **Centre concentration** ≥ target (default 10 % of the surface value): substrate
   reaches the centre, so no enzyme sits idle. Set to 0 to size on η alone.

The model includes an optional external film (mass-transfer) resistance.

## Requirements

- MATLAB R2019b or newer. No toolboxes are needed.
- Optional: Python 3 with NumPy and SciPy, to run the independent checks in `validation/`.

## Quick start

1. Put `PelletDesigner.m` in a folder on the MATLAB path.
2. Type the following in the Command Window:

   ```matlab
   PelletDesigner            % opens the app
   PelletDesigner('test')    % runs the built-in accuracy checks
   ```

3. In the app, press **Load examples**, then **Calculate all**.
4. To add your own system, press **Add system** and edit the cells. Choose the units
   in the dropdowns on the left. Then press **Calculate all**.
5. **Export CSV** saves the table.

## Inputs (one row per system)

| Column | Meaning | Notes |
|---|---|---|
| Vmax | Maximum rate per unit **pellet** volume | Enzyme loading × specific activity. 1 U/mL of pellet = 1 mM/min |
| Km | Michaelis constant | Same concentration units as S |
| S bulk | Bulk substrate concentration | |
| De | Effective diffusivity of the substrate in the pellet | m²/s or cm²/s |
| kc | External mass-transfer coefficient | m/s, cm/s or mm/s. Enter 0 to ignore the film |

## Outputs

- Largest pellet diameter and radius
- Effectiveness factor η
- Centre and surface concentration (as % of the surface and of the bulk)
- Biot number for the film, Bi = kc·L/De (when kc > 0)
- Thiele modulus φ = (R/3)·√(Vmax/(Km·De))
- Zero-order critical diameter, 2·√(6·De·S/Vmax), as a reference
- Which target limits the size ("Limited by")
- Plots: η against diameter, and the substrate profile inside the pellet

## Model

Steady-state diffusion with Michaelis–Menten reaction in a sphere:

    De · (1/r²) · d/dr ( r² · dS/dr ) = Vmax · S / (Km + S)

with dS/dr = 0 at the centre and a film balance at the surface:

    De · dS/dr |_(r = R) = kc · (S_bulk − S_surface)

In dimensionless form, with u = S/Km, x = r/L, L = √(Km·De/Vmax) and Bi = kc·L/De,
the equation is solved numerically by shooting from the centre until the film balance
holds. The effectiveness factor is

    η = 3 · (1 + u_s) · w′(X) / X,   where w = ln u.

Each target gives a centre value. The app uses the one that produces the smaller
pellet.

## Validation

The built-in test (`PelletDesigner('test')`) checks:

| Check | Result |
|---|---|
| First-order limit (S ≪ Km), η against the exact formula | max error 3×10⁻⁷ |
| Zero-order limit (S ≫ Km), radius against the exact formula | max relative error 1×10⁻⁷ |
| Design targets met (no film) | max error 3×10⁻¹⁰ |
| Design targets met (with film) | error 2×10⁻¹⁰ |
| Flux balance at the surface (film) | relative mismatch 7×10⁻¹⁵ |
| Film gives a smaller pellet than no film | confirmed |
| Very large kc (Bi ≈ 1000) approaches the no-film answer | relative difference 1×10⁻⁴ |

An independent solver (SciPy `solve_bvp`, in `validation/`) agrees with the app:

- No-film examples: η and centre concentration agree to within 2×10⁻⁹ and 7×10⁻⁸.
- Film example (Bi = 5.77): η = 0.94997 (app 0.950), centre/surface = 77.54 % (app 77.5 %).
  The small difference comes from rounding the diameter.

Worked examples (targets η ≥ 0.95, centre ≥ 10 %):

| Example | Vmax (mM/s) | Km (mM) | S bulk (mM) | kc (m/s) | Diameter (mm) | Limited by |
|---|---|---|---|---|---|---|
| A (S ≫ Km) | 0.1 | 2 | 100 | 0 | 3.73 | centre |
| B (S ≈ Km) | 0.1 | 20 | 20 | 0 | 1.20 | η |
| C (S ≪ Km) | 0.1 | 100 | 2 | 0 | 1.42 | η |
| D (with film) | 0.1 | 20 | 20 | 1×10⁻⁵ | 1.18 | η |

These examples use illustrative values. Replace them with your own data.

## Assumptions and limits

- Spherical pellets with uniform enzyme loading.
- Steady state, with constant temperature, De and kc.
- No inhibition and no enzyme deactivation.
- Not yet validated against experimental pellet data. Compare the results with
  your own measurements before using them for design.

## Files

- `PelletDesigner.m`: the app and its self-test
- `validation/bvp_check_no_film.py`: independent check, no film
- `validation/bvp_check_film.py`: independent check, with film
- `LICENSE`: MIT licence

## Licence

MIT. See `LICENSE`.
