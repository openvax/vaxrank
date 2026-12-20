# Shared fixture mechanics

Vaxrank started using the shared Sid reads in 3.26. The current recipe
pins the `openvax-v3` manifest from [Osteosarc](https://github.com/iskandr/osteosarc/issues/121).
The package contains no Sid reads. Every cohort retains its reviewed record
digests, order and multiplicity. The retrieval files have Vaxrank-specific
names. Their parent members remain identifiable in the export manifest.
See [TEST_DATA.md](../TEST_DATA.md) for offline validation and migration.
