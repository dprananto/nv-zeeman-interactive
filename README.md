# NV Zeeman Interactive

Interactive simulation of the Zeeman splitting of NV centres in (100)-cut diamond.
Sliders set the field direction (θ, φ) and magnitude; the left panel shows the
energy levels of one NV orientation, the right panel the ODMR frequencies of all four.

- `src/nv_zeeman_interactive.py`: the interactive GUI (matplotlib)
- `src/nv_zeeman_simulation.py`: the physics (spin Hamiltonian, ODMR frequencies)

## Run from source

    pip install numpy scipy matplotlib
    python src/nv_zeeman_interactive.py

## Standalone programs

- **Windows:** built automatically by GitHub Actions on every push. Open the
  *Actions* tab, choose the latest "Build Windows exe" run, and download
  `NV-Zeeman-Interactive-Windows` under *Artifacts*. Or run `build_windows.bat` on a Windows PC.
- **macOS:** run `./build_app.sh` on a Mac.
