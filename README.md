<h1 align="center">MuonDensityMapping</h1>

This project was part of thesis work "Investigation of muon tomography applications for imaging underground structures" (<i>version only in polish</i>) done in University of Łódź by Kacper Dorszewski under supervision of prof. Tadeusz Wibig. The aim of the project was to adapt the CREDO-Maze software, which will process and visualise the obtained data, to the existing cosmic radiation measuring station system. The designed system enables imaging of internal rock mass structures by directional absorption of secondary cosmic radiation muons. Field tests had been conducted in the Nagórzyckie Caves in Tomaszów Mazowiecki. Work resulted in publication Wibig, T., Dorszewski, K., Karbowiak, M., & Radecki, Ł. (2026). <i>Muon Tomography of Subsurface Structures in the Nagórzyce Cave System.</i> Applied Sciences, 16(11), 5467. https://doi.org/10.3390/app16115467.

<img width="1026" height="845" alt="applsci-16-05467 pdf" src="https://github.com/user-attachments/assets/7a063bc2-4d1f-4f93-988e-c1dd4648ad1d" />

## Short characteristis of the detector
<img align="right" width="50%" alt="detektor_bkgless" src="https://github.com/user-attachments/assets/2766f0b1-8309-4071-813a-fbea22dc62d2" />

The muon detector is mounted horizontally and aligned along the North–South axis. It is only capable of detecting particles arriving horizontally. Because of the symmetry of the detector, it cannot distinguish whether a particle approached from direction φ or φ + 180°, so the azimuthal angle φ is restricted to the range: `0° ≤ φ ≤ 180°`. The black boxes on the end are the scintillation detectors - created thanks to another project done in University of Łódź "Kosmos Widziany z Łodzi" as part of collaboration "CREDO-Maze" - more can be read in Wibig, T., Karbowiak, M., Radecki, Ł., Dorszewski, K., Pabisiak, J., Siekierski, P., & Witaszczyk, B. (2026). <i>CREDO-Maze project: global network of small extensive air shower arrays.</i> The European Physical Journal C, 86, 234. https://doi.org/10.1140/epjc/s10052-026-15486-6

<br clear="right"/>

# Theory 
We use simple parametrisation, that describes the behaviour of attenuation of muons in soil, which is approximately exponential.

$$
\Phi(\rho) = N_1 \exp(-a\rho) + N_2 \exp(-b\rho)
$$

For geological measurements, it is useful to use column density, expressed as:

$$
\rho(L) \equiv \int_{L} \rho_{\text{rock}}(x, y, z) \, dL
$$

How to understand that simply. We assume that high-energy cosmic muons travel in straight lines (they are charged, so they don't really travel exactly straightly, but due to high energies = high velocity it's really good approximation). While empty cave chambers gives no resistance ($\rho \approx 0$), the surrounding sandstone ($\rho \approx 2.0\text{ g/cm}^3$) absorbs them.

If the terrain around the Nagórzyce Caves were a completely flat, infinite slab of rock, any horizontally traveling muon would face an infinite thickness of sandstone and be completely blocked—meaning zero horizontal muons would ever reach the detector. The fact that horizontal muons *are* detected relies on irl topography (such as slopes, valleys, and cave entrances), where horizontal lines eventually exit the hillside into open air, making the rock thickness finite. Also the earth is not flat - so straight horizontal lines will sooner or later in curved planet leave from the surface.

So how we fix that? To account for the finite thickness of the hill and limit the effective detection range, the muon flux model is multiplied by a truncation function $f_{\text{cut}}(r)$:

$$
\Phi(\rho) = \left( N_1 e^{-a\rho} + N_2 e^{-b\rho} \right) \times f_{\text{cut}}(r)
$$

Depending on how sharply (we want!) the flux to drop off with distance $r$ relative to the characteristic cutoff scale $r_{\text{cut}}$, two forms are used:

* **Exponential cutoff:**
  $$f_{\text{cut}}(r) = \exp(-r / r_{\text{cut}})$$
* **Gaussian cutoff:**
  $$f_{\text{cut}}(r) = \exp\left(-(r / r_{\text{cut}})^2\right)$$

...and then we can compare our guesses with chi-squared tests to evaluate, which truncation function is "the best" (plot-twist there is never perfect fit).

# 📊 Data preparation

## 2025

How to use the software in steps. So we need to have just another data from detector `.log`.
1. Read source `.log` file using `read.cpp`. As result you gonna have different files, with different coincidences (ie. coin_34f means the detection between 3rd and 4th detector, the f means false - physically impossible, but valid data due to detector's efficiency which is lower than 100%).
2. Now you can plot first histogram with `his_all.c`.

You can either do it just for one series or multiple one. In the each programme you will find START= END=, just numerise correctly the data, and then pick the right number (ie. just want data_1 -> START=1 END=1; want data 1,2,3 -> START=1 END=3). With histogram just look at and write the number of series ie. `datasets = {1,2,5,6}`.

You can combine data using `add_to_all.cpp`, then if you have multiple `.log` files, you just get one to analyse. If you want specific rotations, use `3_single_rotation.cpp` - then you get as result a folder with separated data for each rotation. With `select_rotations.cpp` you can choose specific data rotation from specific data series. When you cleaned your data from specific (bad) rotations, you can do it also with specific data series with `select_data.cpp` - just select data to combine together (and don't include one, that you wanna exclude). If you wanna add to series just few rotations, from another serie then use `add_to_series.cpp`.
   

# 📊 Results

This section summarizes the muon flux measurements conducted throughout 2025 and 2026. The following analysis is based on the cumulative dataset collected by pupilsof High School No. 1 in Tomaszów Mazowiecki.

<img align="right" width="50%" alt="wykres_kolowy" src="https://github.com/user-attachments/assets/371a980b-0bd0-4933-bd8b-9af5ac2a76ec" />

This overlay maps the measured horizontal muon flux directly onto the layout of the Nagórzyce Cave system within a 50 m probing radius, with the telescope positioned right at the center. The red bars show how intense the muon flux is from each direction, while the black circle labeled `Avg: 3.8` marks the overall mean count rate (in muons per hour) and acts as a visual baseline to spot directional excesses or deficits. To keep the graphic clean and easy to read, the absolute scale of the bars is omitted, focusing instead on the relative contrast between solid rock and underground voids.

Looking around the dial, the data lines up well with the actual cave geometry, showing clear ~2$\sigma$ deviations from the baseline model. The biggest jump—an ~18% increase in muon flux—appears across the `120°–160°` sector, pointing straight toward the main cave entrance and the large southeastern chambers where the sandstone cover is much thinner. Similar >2$\sigma$ spikes in the `40°–45°`, `150°–155°`, and `160°–165°` bins confirm that the setup can pick up neighboring caverns. On the flip side, the flux drops off noticeably along the `0°–5°` and `175°–180°` directions due to thick, solid sandstone along the north–south axis, and dips again around `100°–105°`, where a known collapsed zone reinforced with a dense concrete escape shaft blocks more particles. Interestingly, there is also an unexpected muon excess in the `75°–80°` bin that does not match any known chambers on archival maps. Because the detector uses simple coincidence logic without Time-of-Flight (ToF) tracking, it cannot tell whether particles arrive from the front or the back—meaning this signal could point either to an unmapped rock irregularity at `75°–80°` or to an undocumented void directly behind the station at `255°–260°`.
<br clear="right"/>

<img align="left" width="50%" alt="wykres_histogramowy" src="https://github.com/user-attachments/assets/ce29daba-96db-4e5d-b6d7-e5117c5bc823" />

While the polar overlay gives a quick visual map of the voids, this chart on the left lays the exact same directional data out flat (`0°` to `180°`) with hard numbers for a proper statistical comparison. In the top panel, the blue histogram shows the measured muon rate (counts per hour) against the red theoretical baseline derived from the Bugaev model and the known cave geometry. Peaks where blue rises above red indicate thinner rock or open chambers, while dips below red point to denser obstructions.

The bottom panel converts those differences into standard deviations ($\sigma$) to separate real underground structures from random noise, with dashed lines marking the $\pm 2\sigma$ significance threshold. Any bin crossing those lines confirms the anomalies seen on the polar map—most notably the $>2\sigma$ excesses from known chambers and the entrance sector (`40°–45°`, `120°–125°`, `160°–165°`), the unexplained `75°–80°` spike, and the $-3\sigma$ drop at `100°–105°` caused by the reinforced concrete escape shaft.
<br clear="right"/>


## Point Spread Function under development

What also was done in 2025 was a creation of PSF map. To generate it `his2()` is used. In muon tomography, a **Point Spread Function (PSF)** map shows how the detector "smears" a point-like void across the image during reconstruction—giving a direct look at the setup's spatial resolution and geometric limitations.
<img align="right" width="40%" alt="PSF" src="https://github.com/user-attachments/assets/0145ac87-1269-4139-9e8a-7077a660e32c" />
The **red star** at `(0, 0)` marks the telescope's position inside the cave system, overlaid on the black outlines of the known Nagórzyce chambers, while the **yellow circle** (`r ≈ 70 m`) indicates the effective detection range set by the truncation radius ($r_{\text{cut}}$). Because a single detector only measures the incoming direction of a muon rather than the distance to a cavity along its path, any reconstructed signal stretches radially outward like a lighthouse beam. On top of that, since the coincidence setup lacks Time-of-Flight (ToF) tracking to tell front from back, every bright wedge on one side has an identical mirror image $180^\circ$ opposite it. The grayscale bar (`0.83 – 1.0`) shows the normalized reconstruction response: bright white sectors highlight directions with strong contrast from open chambers (like the large southeastern caverns), whereas dark wedges (such as the north–south axis along $X \approx 0$) correspond to solid sandstone where the signal drops off. Ultimately, the map illustrates a key trade-off of single-station muography: great angular resolution for pinpointing *which direction* a cavern lies in, but radial blurring along the line of sight without a second telescope to triangulate distance.
<br clear="right"/>

In 2026 the PSF was used in order to simulate, if detector have enough precision to detect a void. This was done due to the results - to confront the simulation with findings.

<p align="center"><img width="80%" alt="theory" src="https://github.com/user-attachments/assets/6a16b774-e0c3-4bb7-af3a-b286686654e8" /></p>

To test whether the detector can actually resolve an unknown cavern, we first simulated the expected directional muon flux using our theoretical parameterization and the existing map of the grottoes. Next, we artificially carved a synthetic void into the 2D cave map, re-ran the simulation, and compared the two outputs—producing the difference map shown above. In the asymptotic limit of infinite measurement time (an ideal, noise-free scenario), the telescope clearly has enough angular resolution to make the hidden void stand out.

In real-world measurements, however, limited statistics introduce Poisson noise that heavily blurs the picture. With only ~5,000 recorded coincidences in this phase of the study, statistical fluctuations reach roughly 8.5%, completely washing out the subtle signal of the synthetic void and making it indistinguishable from background noise - which is showed below.
<p align="center"><img width="80%" alt="Tekst akapitu" src="https://github.com/user-attachments/assets/f3bc311a-a12d-4d40-b83d-ddc85362a3b6" /></p>

### Multi-Detector Triangulation & Void Localization

<p align="center"><img width="942" height="300" alt="Untitled" src="https://github.com/user-attachments/assets/da7337dc-9e12-4ef9-98c9-8292f07d8e17" /></p>

To overcome the radial blurring and $180^\circ$ directional ambiguity of a single station, we can combine measurements from multiple telescopes placed at different vantage points. As shown in the simulation above, **Telescope 1** at `(0, 0)` and **Telescope 2** at `(-10, -20)` each see the void as a smeared, symmetrical double-wedge along their respective lines of sight (within their ~50 m effective detection circles).

However, when you multiply their normalized responses together (`T1 * T2` in the right panel), the ghost images and radial streaks cancel out, leaving a single bright spot right where the two beams intersect. Using just **two detectors** is already enough to triangulate the void's actual position and estimate its rough dimensions, while adding a **third telescope** from another angle nails down the exact geometry and eliminates any remaining shape distortion.

<p align="center"><img width="80%" alt="PSF_hole" src="https://github.com/user-attachments/assets/0c6d379d-4a37-4680-ba1b-28e39ef7bae2" /></p>

Just to show that two points might not be enough to determine the size of void - therefore sufficient are three of them - on which PSF I'm still working.


## 📂 Files Overview

### `read.cpp`

Handles reading, processing, and filtering of `.log` files. Key functionalities include extracting fields, converting them to numbers, calculating angles, and filtering coincidence events.

#### Functions

`read_line(position, line_size, line)` – Extracts a semicolon-separated field from a line.
`read_int(position, line_size, line)` – Returns the integer value of a field.
`read_binary_string(position, line_size, line)` – Returns the field as a string.
`read_bit(position, line_size, line)` – Returns a single bit (0 or 1) from a field.
`output_data(file_data, file_angles)` – Reads a `.log` file, extracts fields 1, 2, and 13, and saves them to a new file.
`time_to_angle(file_angles)` – Computes the angle for each line based on rotation direction and time difference; appends as a new field.
`coindidence(file_angles, file_coincidence)` – Filters lines where field 1 equals `"000000"` and writes selected fields to output.

### Workflow

1. Read source `.log` file
2. Extract relevant fields using `read_line`
3. Compute angles with `time_to_angle`
4. Save processed data to `angles_*.txt` and `coin_*.txt`

## 📊 Histograms in ROOT (outdated)

### `his1()` – 1D Histogram

Creates a 1D histogram for angles 0°–180°, styling: red line, semi-transparent fill, grid on X/Y axes.
Data read from `Output/test.txt`. Visualizes particle count vs. angle.

### `his2()` – 2D Angular Gaussian Map

Creates a 2D histogram representing angular distribution of muons.

Each angle generates contributions in two directions: θ and θ + 180°, because detector cannot tell the difference as is is measuring from both sides. The whole rotation of detector which is placed horizontally is 180 degree. Detector is marked as a black dot at (0,0). Data read from `Output/test.txt`.

## Results

* `angles_*.txt` – Files with calculated angles for each event.
* `coin_*.txt` – Filtered files with events meeting `"000000"` criterion.
* `his1()` – 1D histogram showing counts vs. angle.
* `his2()` – 2D angular PSF map showing spatial distribution of particle directions.


# 📘 Artificial simulation of Horizontal Muons (outdated)

This simulation reproduces the angular distribution of horizontal muons in an underground environment, specifically modeling an enhanced flux arriving from a nearby cavity located at an azimuth of 30∘–50∘. To achieve this, the system employs a Monte Carlo approach that generates one muon per hour, assigning each particle a zenith angle restricted to 85∘–95∘ to ensure a nearly horizontal trajectory. The azimuthal distribution uses a mixture model: while half the muons are distributed uniformly across the full 180∘ range, the other half are specifically sampled from the cave's coordinates to represent the reduced rock overburden.

The geometry assumes a 10 cm×20 cm horizontal detector aligned on a North–South axis, where each hit is assigned a precise impact coordinate and direction vector. By logging these parameters—including the hour index and xyz vector components—into a structured format, the simulation provides a controllable baseline for studying muon tomography. This setup allows researchers to calibrate physical detectors, distinguish local topological features from background noise, and develop future extensions such as depth-dependent energy loss and 3D track visualization.

`muon_generate.cpp` its a simulation program that generates a dataset of horizontal muon arrivals (technically program doesn't distinguish particles - just a coincidance between detectors). The simulation is based on Monte Carlo approach, using the Mersenne Twister engine to sample trajectories for a configurable number of hours. Each particle is assigned a zenith angle between 85∘ and 95∘ to maintain a horizontal orientation. The azimuthal distribution is determined by a probability parameter (pcave​), which directs a specific percentage of muons to originate from a narrow window between 30∘ and 50∘. This localized concentration is taken arbitrary just to represent a cave corridor or empty space from which we can detect the increased transmission of muons.

The code calculates these angles in radians using the <cmath> library and then converts the resulting azimuths back into degrees for storage. Each generated muon is recorded as a single angular entry in an output file named test.txt. This data reflects the expected physical symmetry of a horizontal detector that cannot distinguish between opposite directions, restricting the azimuthal range to 0∘–180∘. The program provides a direct numerical output of these events, allowing for the analysis of angular excesses caused by specific geological features.

Then this PSF map is created in order to test if visualisation is efficient for humans to read. The test dataset contain a sample of muons, that came more from one direction chosen arbitrary from 30 to 50 degrees. Results of this test can be seen below.

<p align="center"><img width="624" height="612" alt="Screenshot 2026-01-18 at 17-03-00 D _MuonDensityMapping_results_PSF_test_PSF_test pdf - PSF_test pdf" src="https://github.com/user-attachments/assets/0c7633a2-4475-4bc3-9862-b46f6e2efcb1" /></p>

# ROOT practical remarks of usage on Windows OS

If you encounter the following error when trying to run `thisroot.ps1` in PowerShell:

```text
C:\root\bin\thisroot.ps1 : File C:\root\bin\thisroot.ps1 cannot be loaded because running scripts is disabled on this system. For more information, see about_Execution_Policies at 
https:/[go.microsoft.com/fwlink/?LinkID=135170](https://go.microsoft.com/fwlink/?LinkID=135170).
At line:1 char:1
+ C:\root\bin\thisroot.ps1
+ ~~~~~~~~~~~~~~~~~~~~~~~~
    + CategoryInfo          : SecurityError: (:) [], PSSecurityException
    + FullyQualifiedErrorId : UnauthorizedAccess
```
To fix this, run the following command in your PowerShell to allow executing local scripts:

`Set-ExecutionPolicy -ExecutionPolicy RemoteSigned -Scope CurrentUser`

And then proceed as usual - example:
`C:\root\bin\thisroot.ps1`
`root ROOT-Histograms\generate_all_histograms.C`

or be normal, use Penguin :)

# Bibliography

### Subsurface Muon Tomography (Caves, Tunnels & Fractured Zones)
* **Balázs, L., Hamar, G., Csicsek, Á., et al. (2025).** *Detection of fractured zones, faults, and cavities by high resolution muon tomography in the Buda Hills*. Scientific Reports, 15, 17514. DOI: `10.1038/s41598-025-02510-0`
  - *Focus: High-resolution underground muon tomography for mapping geological faults and karstic cavities.*
* **Surányi, G., et al. (2025).** *Underground muography measurements by the HUN-REN Wigner Research Centre for Physics*. Journal of Applied Physics, 138, 064903. DOI: `10.1063/5.0273449`
  - *Focus: Experimental methodologies and field results of subsurface muographic surveys.*
* **Balázs, L., et al. (2023).** *3-D muographic inversion in the exploration of cavities and low-density fractured zones*. Geophysical Journal International, 236, 700–710. DOI: `10.1093/gji/ggad428`
  - *Focus: 3D tomographic reconstruction algorithms for identifying underground voids and density anomalies.*
* **Han, R., et al. (2020).** *Cosmic muon flux measurement and tunnel overburden structure imaging*. Journal of Instrumentation, 15, P06019. DOI: `10.1088/1748-0221/15/06/P06019`
  - *Focus: Attenuation-based imaging of rock overburden structures above underground tunnels.*
* **George, E. P. (1955).** *Cosmic rays measure overburden of tunnel*. Commonwealth Engineer, 455–457.
  - *Focus: Pioneering application of cosmic-ray muon attenuation to determine rock overburden thickness.*

### Site-Specific Speleology & Geological Context (Nagórzyce Caves)
* **Szelerewicz, M., & Urban, J. (2004).** *Groty Nagórzyckie* [Nagórzyce Caves]. Jaskinie, 37(4), 18–20.
  - *Focus: Speleological documentation, spatial layout, and archival mapping of the Nagórzyce subterranean sandstone workings.*
* **Di Giuseppe, D., et al. (2016).** *Relationship between particle density and soil bulk chemical composition*. Geoderma, 274, 28–41. DOI: `10.1016/j.geoderma.2016.03.023`
  - *Focus: Estimating bulk geological material density required for accurate muon attenuation modeling.*

### Archaeological & Volcanic Muography
* **Procureur, S., et al. (2023).** *Precise characterization of a corridor-shaped structure in Khufu’s Pyramid by observation of cosmic-ray muons*. Nature Communications, 14. DOI: `10.1038/s41467-023-36351-0`
  - *Focus: High-precision muographic localization and dimensional analysis of the North Face Corridor in the Great Pyramid.*
* **Morishima, K., et al. (2017).** *Discovery of a big void in Khufu’s Pyramid by observation of cosmic-ray muons*. Nature, 552, 386–390. DOI: `10.1038/nature24647`
  - *Focus: Detection of large internal structural cavities inside Khufu's Pyramid using cosmic-ray muon radiography.*
* **Alvarez, L. W., et al. (1970).** *Search for Hidden Chambers in the Pyramids*. Science, 167(3919), 832–839.
  - *Focus: Foundational archaeological muon tomography experiment conducted in Chephren's Pyramid.*
* **Tioukov, V., Alexandrov, A., Bozza, C., et al. (2019).** *First muography of Stromboli volcano*. Scientific Reports, 9. DOI: `10.1038/s41598-019-43131-8`
  - *Focus: Internal density imaging of volcanic edifices using nuclear emulsion detectors.*
* **Marteau, J., et al. (2017).** *DIAPHANE: muon tomography applied to volcanoes, civil engineering, archaeology*. Journal of Instrumentation, 12, C02008. DOI: `10.1088/1748-0221/12/02/C02008`
  - *Focus: Cross-disciplinary deployment of portable muon telescopes in geophysics and structural imaging.*
* **Tanaka, H. K. M. (2016).** *Instant snapshot of the internal structure of Unzen lava dome, Japan with airborne muography*. Scientific Reports, 6, 39741. DOI: `10.1038/srep39741`
  - *Focus: Rapid density profiling of shallow geological structures.*
* **Ambrosino, F., Anastasio, A., et al. (2015).** *The MU-RAY project: detector technology and first results*. Journal of Instrumentation, 10, C08025. DOI: `10.1088/1748-0221/10/08/C08025`
  - *Focus: Scintillator-based muon telescope design for field radiography.*
* **Tanaka, H., Kusagaya, T., & Shinohara, H. (2014).** *Radiographic visualization of magma dynamics in an erupting volcano*. Nature Communications, 5, 3381. DOI: `10.1038/ncomms4381`
  - *Focus: Tracking temporal density variations using directional muon flux measurements.*
* **Gibert, D., Beauducel, F., Déclais, Y., et al. (2010).** *Muon tomography: Plans for observations in the Lesser Antilles*. Earth, Planets and Space, 62, 153–165. DOI: `10.5047/eps.2009.07.003`
  - *Focus: Feasibility and geometric modeling for geological muon radiography.*
* **Tanaka, H. K., et al. (2007).** *High resolution imaging in the inhomogeneous crust with cosmic-ray muon radiography: The density structure below the volcanic crater floor of Mt. Asama, Japan*. Earth and Planetary Science Letters, 263, 104–113. DOI: `10.1016/j.epsl.2007.09.001`
  - *Focus: Resolving shallow subsurface density heterogeneities.*

### Detector Systems & Compact Scintillation Arrays (CREDO-Maze)
* **Wibig, T., et al. (2026).** *CREDO-Maze project: global network of small extensive air shower arrays*. The European Physical Journal C, 86, 234. DOI: `10.1140/epjc/s10052-026-15486-6`
  - *Focus: Architecture, coincidence logic, and performance of compact plastic scintillation detector stations.*
* **Wibig, T., & Karbowiak, M. (2022).** *CREDO-Maze Cosmic Ray Mini-Array for Educational Purposes*. Symmetry, 14. DOI: `10.3390/sym14030500`
  - *Focus: Low-cost, modular scintillation detector hardware repurposed for cosmic-ray and muon flux measurements.*

### Atmospheric & Underground Muon Flux Modeling
* **Su, N., et al. (2021).** *A Comparison of Muon Flux Models at Sea Level for Muon Imaging and Low Background Experiments*. Frontiers in Energy Research, 9, 750159. DOI: `10.3389/fenrg.2021.750159`
  - *Focus: Benchmarking analytical and Monte Carlo open-sky muon flux models for muography simulations.*
* **Bugaev, E. V., et al. (1998).** *Atmospheric muon flux at sea level, underground, and underwater*. Physical Review D, 58(5), 054001. DOI: `10.1103/PhysRevD.58.054001`
  - *Focus: Theoretical parameterization of muon energy spectra and attenuation through rock and water.*
* **Gaisser, T. K., Engel, R., & Resconi, E. (2016).** *Cosmic Rays and Particle Physics* (2nd ed.). Cambridge University Press. DOI: `10.1017/CBO9781139192194`
  - *Focus: Standard reference on atmospheric lepton production, zenith angle distributions, and energy loss in matter.*
* **Navas, S., et al. (Particle Data Group) (2024).** *Review of Particle Physics*. Physical Review D, 110, 030001. DOI: `10.1103/PhysRevD.110.030001`
  - *Focus: Reference data on muon properties, stopping power ($dE/dx$), and cosmic-ray sea-level flux parameters.*
