# Device CBC restart with opposing reflection

The two files hold a two-rank steady-state solution with two groupsets.
Each rank owns one hexahedron. The cell graph is acyclic.
The two x boundaries reflect. Each groupset has 32 lagged values on rank 0.
The scalar and angular fluxes are 1 and 2 in the two groups.

The files use cellwise restart format 3 and the generic layout fingerprint.
The checked-in files and their model first appear in
`1103208fa880ce3f9a3287fe78095958b165a29b`. Its parent,
`7533dcd42ae2f7c21778f26e61b2fd72420df36b`, writes the generic
fingerprint for device CBC. The original writer revision is unknown.

To generate the legacy format, use an executable built from that parent
and the input deck from `1103208fa`. Run from a clean directory.

```sh
CBC_WRITE_LEGACY_FIXTURE=1 mpirun -np 2 "$writer_executable" -i "$input_dir/cbc_device_restart.py"
```

The checked-in SHA-256 values are below. The generation command has no
byte-for-byte reproduction record.

| File | SHA-256 |
| --- | --- |
| `reflecting0.restart.h5` | `d4b1d7b2f9fd048ea535af482dd58e0348ad37f4717deb19df8810880302d0b2` |
| `reflecting1.restart.h5` | `f7607c5f4bb9f01d9f0243680d230b1775fd8159d94b4676b41edf25734ea8b8` |
