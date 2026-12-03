# Test fixtures

Synthetic files (made for the tests, in the repository): `mesh.csv`,
`microbej_*.csv`, `objectj.txt`, `objects.csv`, `oufti.csv`, `spots.csv`,
`stack.tif`, `stack_mesh.csv`, `timelapse.csv`, `examples.rds`.

Small pieces of real output files are used by `test-importers-real.R`. They come
from unpublished data, so they are **not in the repository** (see `.gitignore`)
and their tests are skipped when the files are missing:

| File | Contents |
|---|---|
| `oufti_objects.csv` | Oufti CSV export with objects: header and 10 cells from frames 1-2 |
| `ilastik/crop_mask.tiff`, `ilastik/crop_table.csv` | Ilastik object classification: 2 pages of a stack cropped to 300 x 300 px, with the matching rows of the object table (14 objects, 2 classes). The tests copy the mask to Ilastik's name `crop_Object Predictions.tiff` (a space is not allowed in package file names). |
| `supersegger/xy1/cell/` | 4 SuperSegger cell files of frame 1 |

The maintainer cuts them from local data with `data-raw/make_real_fixtures.R`
(also not in the repository, as it contains local paths). Any small export of the
same kind can take their place.
