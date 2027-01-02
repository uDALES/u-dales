# uDALES Coastal Showcase Film Example

Compact templates and scripts reproducing the `0.25 m` (`1024 x 512 x 192`) uDALES coastal showcase film:

- `generate_udales_city.py` — Parametric coastal `uDALES` city generator (Montserrat ExtraBold letterforms, bold architectural roofs, uniform ~0.5 m remeshing, promenade double tree row + rounded shrubs).
- `namoptions.957.template` — Template uDALES namelist for `0.25 m` stretched LES (`1024 x 512 x 192`, `dzlin = 0.25 m`, `hlin = 36 m`, `stl_ground = .true.` (generate the city with `--with-ground`: the ground is a facet surface; the pre-processing writes the facet counts into `&WALLS`), `courant = 0.75`, `diffnr = 0.20`).
- `scalarsourcep.inp.template` — 4 upwind Venturi-channel pedestrian-height point emitters (`sigS = 0.55 m`, `SS = 6.0 g/s`) enabled at Chapter C via warm-start segment chaining.
- `build_film_configs.py` — Generates the 30.0 s (`720 f @ 24 fps`) 16:9, 9:16 social, and 5 s seamless top-down loop Blender configs.
- `compose_film.py` — Swappable PIL typography overlay generator (minimal lower-third chapter labels + sea-grouped end card) and FFmpeg encoder.

Third-party CC0 Poly Haven assets and SIL OFL Montserrat fonts are not committed to the repository; see `docs/udales-blender-credits.md` for exact source URLs and licences.
