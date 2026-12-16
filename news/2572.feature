Added `find_pits` to `landlab.utils.find_pits` for identifying pits in node
fields independently of `DepressionFinderAndRouter`. The new function is
accelerated with *cython*, optionally uses *openmp*, operates on general
grids, and is optimized for *D4* and *D8* raster grids.
