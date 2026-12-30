# A solver for Wave- and Particle-like Phonon Transport (WPPT)

 WPPT (Wave- and Particle-like Phonon Transport) uses atomic velocities from molecular dynamics (MD) simulations and harmonic phonon eigenstates to study phonon coherence and thermal transport.
- **NMa** projects atomic velocities onto phonon modes and calculates their spectral energy densities.
- **PWave** applies a wavelet transform to the projected velocities to obtain coherence time or coherence length distributions.
- **WPpt** estimates phonon lifetimes and coherence times and calculates thermal conductivity.

Run NMa and PWave for coherence analysis. WPpt can use their temporal results, mode spectra alone, or previously saved lifetimes and coherence times.

## 1. Installation and execution

### Prerequisites for Linux

- **NMa** requires an MPI Fortran compiler such as `mpiifort` or `mpifort` and the FFTW3 library.
- **PWave** requires an NVIDIA GPU and a CUDA Fortran compiler such as `nvfortran`.
- **WPpt** requires Python 3 with NumPy and SciPy. Install PyInstaller to build the standalone executable.

### Compilation

- Edit the compiler settings and library paths in `Src/Makefile` to match your system. From the WPPT root directory, run
- Type make. Three executables, **NMa**, **PWave_GPU**, and **WPpt**, will be generated in `bin/`

### Running WPPT

**Use a separate directory for each trajectory**. Prepare `CONTROL.WPPT` and the required input files in your working directory. Replace `/path/to/WPPT` with your installation path. Run only the commands needed for your calculation.

For temporal or spatial coherence, run NMa on CPUs, then PWave on one GPU in the same directory.

```bash
mpirun -np 4 /path/to/WPPT/bin/NMa
/path/to/WPPT/bin/PWave_GPU
```

To estimate lifetimes and coherence times, prepare the numbered sample directories described in Section 3 under **WPpt**, then run

```bash
/path/to/WPPT/bin/WPpt
```

For spectral fitting alone (`times_mode= 3`), skip PWave. If you already have both time files (`cal_mode= 3` in WPpt), run only WPpt. The input files and control parameters for each module are described in the following sections.
## 2. Input files

### Atomic Velocities and Structure

#### `vx/vy/vz.bin`

These files contain the x, y, and z components of atomic velocities in Å/ps, respectively.

**Format**
```
v_1,1       v_1,2       ...  v_1,Natom
v_2,1       v_2,2       ...  v_2,Natom
...
v_Ntotal,1  v_Ntotal,2  ...  v_Ntotal,Natom
```

- `v_n,a` is the velocity component of atom `a` at time `n`. 
- Write one frame at a time, with the atom index varying fastest. Keep the same atom order as in `periodicity.dat`.
- Use the exact filenames above. Store each value as an 8-byte double in a continuous binary stream without headers, separators, or record markers.
- Each file should contain `8 × Natom × Ntotal` bytes.

Atomic velocities can come from LAMMPS, GPUMD, or ab initio MD simulations:

**LAMMPS**
- See `example/MD/lammps/in.emd`. Sort atoms by ID and write each velocity component to a separate file. 
- Remove frame headers and block markers from standard LAMMPS binary dumps before running NMa.
- Alternatively, check `tools/dump_custom.cpp` for compatibility with your LAMMPS version and rebuild LAMMPS with it. 
- With `units metal`, velocities are expressed in Å/ps. No unit conversion is required.

**GPUMD**
- See `example/MD/gpumd/run.in`. 
- The supplied `tools/dump_velocity.cu` appends velocities in Å/fs. Start each trajectory in a fresh directory. 
- Alternatively, use `tools/gpumd2binary.f90` to split `velocity.out` into three binary files. The converter preserves the original velocity units.
- Starting from GPUMD v3.4, `dump_velocity` outputs atomic velocities in Å/fs. Multiply these velocities by 1,000 to obtain Å/ps before running NMa. Earlier versions output velocities in Å/ps and require no conversion.

#### `periodicity.dat`

This file maps each atom in the simulation supercell to a primitive cell and a basis atom.

**Format**
```
Natom
n1  n2  n3  basis_id  mass
...
```

**Example**
```
4
0  0  0  1  28.0855
0  0  0  2  28.0855
1  0  0  1  28.0855
1  0  0  2  28.0855
```

- `Natom` is the total number of atoms in the supercell and must match `Natom` in `CONTROL.WPPT`.
- `n1`, `n2`, and `n3` are the integer translation indices along the three primitive lattice vectors.
- `basis_id` is the atom index within the primitive cell, ranging from 1 to `Ncell`.
- `mass` is the atomic mass in amu.
- The atom order must match the velocity files, and the basis atom order must match `Eigenvector.dat`.

#### `model.xyz` or `position.dat`

Spatial PWave requires one coordinate file. If both files exist, it reads `model.xyz`.

- `model.xyz`: Two header lines followed by `element x y z` for each atom.
- `position.dat`: One row per atom in the form `id type x y z`, without a header.
- Give coordinates in Å and follow the atom order in `periodicity.dat`.

### Phonon Data

A phonon mode `(i, j)` is branch `j` at wavevector `i`. Let `K` be the number of wavevectors (`nKpoints`) and `B` the number of branches (`3 × Ncell`). Indices start at 1. List all `B` branches of each wavevector before moving to the next.

Phonon properties can be obtained from some open-source codes, such as [PHONOPY](https://phonopy.github.io/phonopy/)  and [GULP](http://gulp.curtin.edu.au/gulp/).

#### `Eigenvector.dat`

This file contains the complex eigenvectors of all phonon modes, required for **NMa**.

**Format**
```
real_part  imaginary_part
...
```

- Each row contains the real and imaginary parts of one eigenvector component.
- For each mode `(i, j)`, write the x, y, and z components of each basis atom on three consecutive rows.
- The Cartesian component varies fastest, followed by the basis atom, branch `j`, and wavevector `i`.
- The file contains `K × B × Ncell × 3` rows without a header.

#### `Kpoints.dat`

Required for **temporal NMa**, **spatial PWave**, and thermal conductivity calculations in **WPpt**.

**Format**
```
nKpoints
k_i,x  k_i,y  k_i,z  weight_i
...
```

**Example**
```text
2
0.25  0.0  0.0  1
0.50  0.0  0.0  2
```

- `nKpoints` is the number of wavevectors and must match `nKpoints` in `CONTROL.WPPT`.
- `k_i,x`, `k_i,y`, and `k_i,z` are the reduced coordinates of the wavevector `i`.
- `weight_i` is the integration weight of the wavevector `i`, required only for thermal conductivity calculations.
- The wavevector order must match `Eigenvector.dat` and `frequency.dat`.

#### `frequency.dat`

Required for all **WPpt** calculations and for **temporal PWave** when `Omegafile= True`.

**Format**
```
d_i  omega_i,1  omega_i,2  ...  omega_i,B
...
```

**Example**
```
0.00  1.0  2.0  3.0
0.25  2.0  3.0  4.0
```

- The file contains `K` rows without a header.
- `d_i` is the reciprocal-space distance from the first to the wavevector `i`.
- `omega_i,j` is the frequency of mode `(i, j)` in THz.
- The wavevector and branch order must match `Kpoints.dat` and `Eigenvector.dat`.

#### `Groupvelocity.dat`

Required for thermal conductivity calculations in **WPpt**.

**Format**
```
v_i,j,x  v_i,j,y  v_i,j,z
...
```

**Example**
```text
30   0   0
 0  20   0
 0   0  10
15   0   0
 0  10   0
 0   0   5
```

- The file contains `K × B` rows without a header.
- `v_i,j,x`, `v_i,j,y`, and `v_i,j,z` are the group velocity components of mode `(i, j)` in Å/ps.
- The mode order must match `frequency.dat`.

#### BTE.w_isotopic (optional)

Required for thermal conductivity calculations in **WPpt**, when `isotope= True`.

- The file contains `K × B` rows without a header, which is calculated from [ShengBTE](https://www.shengbte.org/home) software.
- The second column gives the isotope scattering rate in ps⁻¹. The mode order must match `Groupvelocity.dat`.

## 3. Settings in `CONTROL.WPPT`

WPPT reads `CONTROL.WPPT` by line number. Keep all 39 lines in order, including unused entries. Write each setting as `name= value` and use `True` or `False` for switches.

**Example**
```
General{              
Ntotal= 100000
Natom=  35200
Ncell=  44
nKpoints= 11
}
NMA{
cal_mode= T     !S:Spatial; T:Temporal
Delta_time= 0.01
NMA_omega= True
SED= True
DOS= True
Nsample= 20
}
PWave{
cal_mode= T     !S:Spatial; T:Temporal				
Ndisplace= 5
coh_up= 15
coh_down= 0.1
coh_number= 15
Size_WP= 2.0
Nsample= 20
Omegafile= True
*CD_cw= False
ph_decay= True
coh_decay= False
Dimension= 2
}
WPpt{				
cal_mode= 2
times_mode= 1		
Nsample= 1
tau_p_file= tau_P-25-23-45.dat
tau_c_file= tau_C-25-23-45.dat
Volume= 388.2748774    Angstrom**3
Temp_range= 300
isotope= False
Length= False
}
```

### General Settings (Lines 1–6)

- `Ntotal= integer`: Number of saved velocity frames to read.
- `Natom= integer`: Number of atoms in the supercell. This must match the first line of `periodicity.dat`.
- `Ncell= integer`: Number of atoms in the primitive cell. The number of phonon branches is `B = 3 × Ncell`.
- `nKpoints= integer`: Number of wavevectors to analyze.

### NMA (Lines 7–14)

- `cal_mode= S/T`: Use `T` to write mode velocities to `NMAt/` or `S` to write per-atom velocity projections to `Spatial/`.
- `Delta_time= float`: Time between consecutive saved velocity frames in ps. For a maximum frequency `f_max` in THz, use `0 < Delta_time < 1 / (2 × f_max)`. (Temporal only)
- `NMA_omega= True/False`: Average the spectral energy density (SED) of each mode over FFT windows and save it in `NMAw/`. (Temporal only)
- `SED= True/False`: Sum the mode spectra over all branches at each wavevector and save the results in `SED/`. (Temporal only)
- `DOS= True/False`: Sum the spectra over all modes and save the result in `DOS/`. (Temporal only)
- `Nsample= integer`: Number of FFT windows to average per trajectory. Use an integer ≥ 1. (Temporal only)

Both `SED` and `DOS` require `NMA_omega= True`.

### PWave (Lines 15–28)

- `cal_mode= S/T`: Use `T` for temporal analysis of `NMAt/` or `S` for spatial analysis of `Spatial/`. In spatial mode, PWave analyzes only frame `Ntotal`.
- `Ndisplace= integer`: Use a positive integer. In temporal mode, move the wavelet center by this many saved frames. In spatial mode, select each atom as a center with probability `1/Ndisplace`. Use `1` to include all atoms.
- `coh_up= float` and `coh_down= float`: Upper and lower limits of coherence time (ps) or coherence length (Å). Set `0 < coh_down < coh_up`. (Temporal and spatial)
- `coh_number= integer`: Number of evenly spaced widths, including both limits. Use at least 2. (Temporal and spatial)
- `Size_WP= float`: The cutoff radius is `Size_WP` times the wavelet width. For example, `Size_WP= 2.0` gives a cutoff of 30 ps at a width of 15 ps. Keep `2 × Size_WP × coh_up` below the saved time span or the coordinate span along each active axis. (Temporal and spatial)
- `Nsample= integer`: Number of autocorrelation windows to average for each coherence time. Use at least one. (Temporal only)
- `Omegafile= True/False`: Set to `True` to read frequencies from `frequency.dat`. With `False`, the frequency is obtained from FFTW of the inputted normal mode velocity. (Temporal only)
- `*CD_cw= True/False`: Save a phonon number distribution map for each mode in `T_C_D/` (time vs. coherence time) or `Sp_C_D/` (position vs. coherence length). `False` is suggested. (Temporal and spatial)
- `ph_decay= True/False`: Save the phonon decay curve from the coherence corrected autocorrelation of each mode in `Decay/`. Required for `times_mode= 2`. `True` is suggested. (Temporal only)
- `coh_decay= True/False`: Save a separate decay curve for each coherence time in `Decay_coh/`. Requires `ph_decay= True`. `False` is suggested. (Temporal only)
- `Dimension= integer`: Use `1` for x, `2` for x and y, or `3` for x, y, and z. (Spatial only)

### WPpt (Lines 29–39)

- `cal_mode= 1/2/3`: Select the calculation type.
  - `1`: Estimate phonon lifetimes and coherence times.
  - `2`: Estimate both times and use them to calculate thermal conductivity.
  - `3`: Calculate thermal conductivity from saved lifetimes and coherence times.
- `times_mode= 1/2/3`: Choose how to estimate lifetimes and coherence times for `cal_mode= 1` or `2`.
   - `1`: Conventional lifetimes from SED and coherence times from coherence distribution function (wavelet transform). Read `NMAw-1/` and `TauC_Dens-1/`.
  - `2`: Lifetimes and coherence times from phonon decay. Read `TauC_Dens-1/` and `Decay-1/`.
  - `3`: Conventional lifetimes (SED) and coherence times from spectroscopy or spectral energy. This method does not require **PWave**.
- `Nsample= integer`: Number of independent trajectories. Use directory suffixes `-1`, `-2`, and so on. For the example above (`times_mode= 1`, `Nsample= 1`), create these links after running PWave and before running WPpt.

```bash
ln -s NMAw NMAw-1
ln -s TauC_Dens TauC_Dens-1
```

- `tau_p_file= filename`: Phonon lifetimes in ps, in the format of `tau_P-*.dat`. (`cal_mode= 3` only)
- `tau_c_file= filename`: Coherence times in ps, in the format of `tau_C-*.dat`. (`cal_mode= 3` only)
- `Volume= float`: Primitive-cell volume in Å³.
- `Temp_range= float / float1 float2 float3`: Specify a single temperature or a range in K. The stop value is excluded. For example, `300 600 100` gives 300, 400 and 500 K.
- `isotope= True/False`: Set to `True` to include isotope scattering rates from `BTE.w_isotopic`.
- `Length= False / True float`: Use `False` to skip the length-dependent calculation or `True 300` to calculate thermal conductivity as a function of sample length at 300 K.

## 4. Outputs

The indices `i`, `j`, `n`, and `a` denote the wavevector, branch, saved velocity frame, and supercell atom, respectively. All start at 1. In filenames, `i_j` identifies a mode and `i_j_n` also specifies the frame.

### NMa

#### `NMAt/NMAt_i_j.dat`

This file contains the time-dependent velocity of mode `(i, j)`.

**Format**
```
t-Modal velocity.
wavevector: i  Branch: j
t_evo  real    imag
t_1    real_1  imag_1
t_2    real_2  imag_2
...
```

- `t_n` is the time of frame `n` in ps, starting at `Delta_time`.
- `real_n` and `imag_n` are the real and imaginary parts of the mode velocity in frame `n`.

#### `NMAw/NMAw_i_j.dat`

This file contains the spectral energy density of mode `(i, j)`.

**Format**
```text
SED for each mode can used for lifetime calculation
wavevector: i  Branch: j
omega    SED
omega_1  SED_1
omega_2  SED_2
...
```

- `omega` is the frequency (THz). `SED` is the spectral energy density averaged over FFT windows.

#### `SED/SED_k_w.dat`

This file contains the spectral energy density at each wavevector.

**Format**
```text
kx     ky     kz     omega    SED
k_1,x  k_1,y  k_1,z  omega_1  SED_1,1
k_1,x  k_1,y  k_1,z  omega_2  SED_1,2
...
```

- `kx`, `ky`, and `kz` are the reduced coordinates of wavevector `i`.
- `SED` is the sum over all branches at wavevector `i` and frequency `omega` (THz).

#### `DOS/DOS_w.dat`

This file contains the density of states summed over all phonon modes.

**Format**
```text
omega    DOS
omega_1  DOS_1
omega_2  DOS_2
...
```

- `DOS` is the density of states at frequency `omega` (THz).

#### `Spatial/Spatial_i_j.dat`

This file contains the velocity projection of each atom onto mode `(i, j)` in each frame.

**Format**
```text
Spatial-time Modal velocity.
wavevector: i  Branch: j  Natom
id     real          imag
1      real_1,1      imag_1,1
...
Natom  real_1,Natom  imag_1,Natom

1      real_2,1      imag_2,1
...
```

- The last number on line 2 is `Natom`. Each frame contains `Natom` rows followed by a blank line.
- `id` is the atom index `a`. In frame `n`, `real_n,a` and `imag_n,a` are the real and imaginary parts of the velocity projection for atom `a`.

### PWave

#### `TauC_Dens/coh_i_j.dat`

This file contains the coherence time distribution of mode `(i, j)`.

**Format**
```
tau_c    TAPND
tau_c,1  TAPND_1
tau_c,2  TAPND_2
...
```

- `tau_c` is the coherence time (ps). `TAPND` is the corresponding normalized time-averaged phonon number density.

#### `T_C_D/time_tau_i_j.dat`

This file contains the phonon number density of mode `(i, j)` as a function of time and coherence time.

**Format**
```
t_evo  tau_c    Ph_number
t_1    tau_c,1  P_1,1
t_1    tau_c,2  P_1,2
...
t_2    tau_c,1  P_2,1
...
```

- `Ph_number` is the phonon number density at center time `t_evo` and coherence time `tau_c`, both in ps.
- Each center spans `coh_number` rows.

#### `Decay/decay_i_j.dat`

This file contains the phonon decay curve of mode `(i, j)`.

**Format**
```text
cor_t  decay
t_1    decay_1
t_2    decay_2
...
```

- `cor_t` is the lag time (ps), starting at zero.
- `decay` is the normalized autocorrelation at that lag.

#### `Decay_coh/decay_coh_i_j.dat`

This file contains a separate decay curve for each coherence time of mode `(i, j)`.

**Format**
```text
cor_t  decay  coh_number  Nlag
tau_c,1
t_1     decay_1,1
t_2     decay_1,2
...
t_Nlag  decay_1,Nlag
tau_c,2
t_1     decay_2,1
...
```

- The header gives the number of coherence times (`coh_number`) and lag points per curve (`Nlag`).
- Each block starts with a coherence time `tau_c` (ps), followed by `Nlag` pairs of lag time `cor_t` (ps) and normalized autocorrelation `decay`.

#### `LenC_Dens/coh_i_j_n.dat`

This file contains the coherence length distribution of mode `(i, j)` in frame `n`.

**Format**
```text
l_c    SAPND
l_c,1  SAPND_1
l_c,2  SAPND_2
...
```

- `l_c` is the coherence length (Å). `SAPND` is the corresponding normalized space-averaged phonon number density.

#### `Sp_C_D/spa_len_i_j_n.dat`

This file contains the spatial wavelet intensity of mode `(i, j)` in frame `n`.

**Format**
```text
x    y    z    l_c    Ph_number
x_1  y_1  z_1  l_c,1  I_1,1
x_1  y_1  z_1  l_c,2  I_1,2
...
x_2  y_2  z_2  l_c,1  I_2,1
...
```

- `x`, `y`, and `z` are the wavelet center coordinates (Å) relative to the minimum on each axis.
- `Ph_number` is the spatial wavelet intensity at coherence length `l_c` (Å). Each center spans `coh_number` rows.

### WPpt

In both time files, `DD-HH-MM` denotes the day, hour, and minute. Each row starts with the input frequency `omega_i,j` (THz). The branch index varies fastest.

#### `tau_P-DD-HH-MM.dat`

**Format** (`times_mode= 1`)
```
The conventional lifetimes from lorentzian fitting
omega_1,1  omega_fit_1,1  tau_P_1,1
omega_1,2  omega_fit_1,2  tau_P_1,2
...
```

**Format** (`times_mode= 2 or 3`)
```
The corrected lifetimes from phonon decay / spectroscopy fitting
omega_1,1  tau_P_1,1
omega_1,2  tau_P_1,2
...
```

- The last column gives the phonon lifetime `tau_P_i,j` (ps). Only `times_mode= 1` includes the fitted peak frequency `omega_fit_i,j` (THz) in column 2.

#### `tau_C-DD-HH-MM.dat`

**Format** (`times_mode= 1, 2 or 3`)
```
The coherence times from density distribution / spectroscopy fitting
omega_1,1  tau_C_1,1
omega_1,2  tau_C_1,2
...
```

- `tau_C_i,j` is the coherence time of mode `(i, j)` in ps.

#### `Thermal conductivity files`

The six files below use 300 K as an example. Columns 2-5 give thermal conductivity in W·m⁻¹·K⁻¹ with the same format. Column 1 gives different variable in different outputs.

- `mode_kappa300K.dat`, `modal_kappa300K.dat` and `accum_kappa300K.dat`: mode-resolved, frequency-resolved, and accumulative thermal conductivity versus frequency (THz), respectively.
- `MFP_kappa300K.dat` and `MFP_accum_kappa300K.dat`: mode-resolved, and accumulative thermal conductivity versus mean free path (Å), respectively.
- `Length_kappa300K.dat`: Thermal Conductivity versus sample length (Å), including boundary scattering.

**Example from `accum_kappa300K.dat`**
```
omega/THz  p-k_clas  p-k_quan  w-k_clas  w-k_quan
...
4.253333   2.607892  2.591643  4.096759  4.071346
```

- `p-k_clas` and `p-k_quan`: Particle-like thermal conductivity with classical and quantum heat capacities, respectively.
- `w-k_clas` and `w-k_quan`: Total thermal conductivity accounting for phonon coherence with classical and quantum heat capacities, respectively.
- The last row of `accum_kappa300K.dat` gives the total thermal conductivity for each model.