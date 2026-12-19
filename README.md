# NV Zeeman Interactive

An interactive simulation of the Zeeman splitting of nitrogen-vacancy (NV) centres
in (100)-cut diamond. Set the direction and strength of a magnetic field and see,
as you move the sliders, the ground-state energy levels and the ODMR frequencies
of all four NV orientations.

![Annotated interface of NV Zeeman Interactive](docs/interface_annotated.png)

*Example with θ = 30°, φ = 20°, |B| max = 50 mT and the cursor at 30 mT.
The window frame and toolbar are not shown.*

## The interface

| No. | Component | What it does |
|:---:|---|---|
| 1 | **Energy levels** | Energies of the three spin states against field strength, for the NV family chosen in (8). |
| 2 | **ODMR frequencies** | Both transition frequencies for all four NV families: solid line = f₋ (lower), dashed line = f₊ (upper). The dotted grey line marks the zero-field splitting D. In the legend, \|cos\| is the alignment between the field and that NV axis: 1 is parallel, 0 is perpendicular. |
| 3 | **Cursor** | Sets the field at which frequencies are read out. Use the slider, type in its box, or click and drag in panel (2). Circles mark f₋ and squares mark f₊. |
| 4 | **Field direction** | θ is the angle from [001] (0–180°). φ is the angle in the (001) plane, from [100] towards [010] (0–360°). |
| 5 | **Maximum field** | Upper end of the field axis in both plots (1–200 mT). |
| 6 | **Exact values** | Type a value for θ, φ or \|B\| max and press Enter. Values outside the range are set to the nearest limit. |
| 7 | **Crystal and field** | The four NV axes, in the same colours as (2), and the field direction **B** as a black arrow. Dashed arrows are the opposite directions. |
| 8 | **NV family** | Chooses which NV orientation panel (1) shows. |
| 9 | **Readout** | f₋ and f₊ of each NV family at the cursor field, in GHz. |

The small red tick on a slider marks its starting value.

## How to use it

1. **Set the field direction** with the θ and φ sliders (4), or type exact angles in (6).
   Check it against the 3D view (7).
2. **Set the field range** with |B| max (5).
3. **Read the frequencies**: click or drag in the ODMR plot (2) to place the cursor,
   then read f₋ and f₊ for each family in (9).
4. **Look at the energy levels** of one orientation by choosing it in (8).

### Examples to try

| Field direction | θ | φ | What you see |
|---|---:|---:|---|
| Along [111] (starting view) | 54.74° | 45° | One NV family is aligned and splits linearly. The other three are equivalent, so their curves overlap. |
| Along [001] | 0° | any | All four families are equivalent and their curves overlap. |
| General direction | 30° | 20° | All four families separate, giving eight ODMR lines, as in the picture above. |

## Download or build the program

**Windows:** GitHub Actions builds the `.exe` on every push. Sign in to GitHub, open the
*Actions* tab, choose the latest "Build Windows exe" run, and download
`NV-Zeeman-Interactive-Windows` under *Artifacts*. You can also run `build_windows.bat`
on a Windows PC with Python installed. The program is not signed, so Windows may show a
warning the first time: choose *More info → Run anyway*.

**macOS:** run `./build_app.sh`. It expects Python at `/opt/anaconda3/bin/python`; edit
that line if yours is elsewhere. The app is written to `dist/`.

## Run from source

With Python 3.10 or later:

```bash
pip install numpy scipy matplotlib
python src/nv_zeeman_interactive.py
```

## The model

For each NV family, the program diagonalises the ground-state spin-1 Hamiltonian,
with z along the NV axis:

$$H/h = D S_z^2 + E (S_x^2 - S_y^2) + \gamma_e (B_x S_x + B_y S_y + B_z S_z)$$

| Parameter | Value |
|---|---|
| Zero-field splitting, D | 2870 MHz (room temperature; about 2877 MHz at low temperature) |
| Strain parameter, E | 0 MHz |
| Electron gyromagnetic ratio, γₑ | 28.025 GHz/T |

To change them, edit the constants near the top of `src/nv_zeeman_simulation.py`.

### Limitations

- **Level labels:** m_s is defined along each NV axis as drawn by the solid arrows in (7).
  If the field points against that axis, m_s = −1 is the upper level and m_s = +1 the lower.
  When the field is nearly perpendicular to the axis, the states mix and the labels are only nominal.
- **High fields:** f₋ and f₊ are measured from the lowest level. For a field along an NV
  axis, the levels cross at about 102.4 mT. Above that the lowest level is no longer
  m_s = 0, so f₋ and f₊ are not the usual m_s = 0 → ±1 transitions.
- **Not included:** hyperfine structure, temperature dependence, linewidths and ODMR contrast.

## Files

| File | Contents |
|---|---|
| `src/nv_zeeman_interactive.py` | Interface (matplotlib) |
| `src/nv_zeeman_simulation.py` | Physics: Hamiltonian, energy levels, ODMR frequencies |
| `docs/make_screenshot.py` | Regenerates the annotated picture above |
| `build_app.sh`, `build_windows.bat` | Build the standalone programs |

## References

- M. W. Doherty et al., *Phys. Rep.* **528**, 1 (2013)
- L. Rondin et al., *Rep. Prog. Phys.* **77**, 056503 (2014)
