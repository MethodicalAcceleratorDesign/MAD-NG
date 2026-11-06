# Frozen LHC B1 inputs

These are byte-for-byte snapshots of the locally supplied `examples/ex-lhc/`
inputs used by this benchmark. The generated lattice header identifies MAD
1.1.11 and 20 February 2026. This identifies the supplied reference, not an
assertion about the current official LHC optics.

`manifest.json` records both compressed and uncompressed SHA-256 hashes.
`lhcb1.mad.gz` uses deterministic gzip compression; `lhc_var0.mad` is unchanged.
No original sequence or optics file is edited by the benchmark.

`verify.py --lhc` unpacks this snapshot into its output directory and passes the
path to MAD-NG using `MAD_FRANCHI_LHC`. To run the optional case directly:

```sh
python3 reference_data.py --output /tmp/franchi-lhc
MAD_FRANCHI_LHC=/tmp/franchi-lhc /path/to/mad ex-franchi-2023.mad lhc-chromatic-basis cpp
```

The full model retains the original element maps. The separate `paper` control
replaces bends with transversely linear native maps and sets their nominal
transverse offsets to zero. It retains their energy dependence. This is a 4D
coasting control of the magnetic Hamiltonian approximation; it is not a proposal
to change MAD-NG's physical model or a 6D canonical completion of those maps.
