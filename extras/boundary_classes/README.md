# Field-boundary classes: `<ID>_boundary_classes.csv`

Assigns each field-boundary polygon (element type 160) one of four vegetation classes (open short, sheltered
tall herb, woodland-edge shade herb, persistent wet candidate), read by ALMaSS through
`BOUNDARY_VEGETATION_CLASS_FILE`. Made for the landscapes used in the regenerative-farming study.

1. Run ALMaSS (github.com/TheALMaSS/ALMaSS_pub, with the Danish crop inputs) for one landscape-only year with
   the soil-water model, settings in `water_template.cfg` (replace `@ID@`; the landscape files and the weather
   file in `LS/`). It writes `hidden_mean_theta.f32`, the mean surface soil water of the hidden year.
2. `python run_boundary_classes.py --landscape <ID> --lsb LS/<ID>.lsb.gz --polyref LS/<ID>_polyref.txt
   --hidden hidden_mean_theta.f32 --out out/<ID>` writes `boundary_initial_classes_<ID>.csv` (the class file)
   and a summary with counts, areas, thresholds and checksums. `collect_boundary_table.py` tabulates the
   classes of several landscapes.

The scripts need only NumPy. Shade comes from the distance to tall element types on the map; wet candidates are
the upper decile of hidden-year soil water.
