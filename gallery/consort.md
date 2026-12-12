# Randomization and allocation concealment

Using stratified permuted-block randomization, eligible participants were randomly assigned to Control or Treatment in a 1:1 allocation ratio (n = 160). The sequence used permuted blocks with randomly varying sizes of 4 and 6, stratified by site (S1, S2); sex (F, M), with 40 allocations per stratum. The allocation sequence was generated with clinical-rand 1.0.0 using a SHA-256 counter-mode deterministic random bit generator (seed commitment SHA-256 9e77035a513dcc39181b7c7e1c53acc40a8aba243b5df327a33622f8e055eef7). Allocation concealment used [sequentially numbered, opaque, sealed envelopes / a central web-based randomization service]; [state who generated the sequence, who had access to it, and how assignments were released]. Randomization was performed by [role] after eligibility was confirmed and informed consent was obtained. The sequence and its cryptographic audit receipt were archived at [location] before enrolment began.

## Audit anchor

- Engine: `permuted-block`
- Allocation ratio: `1:1`
- Total allocations: 160
- Seed commitment (SHA-256): `9e77035a513dcc39181b7c7e1c53acc40a8aba243b5df327a33622f8e055eef7`
- Schedule (SHA-256): `9dc1abea2500086036c35d34fb3646a0151c6c771fb080a3fe69e1a2bb229955`

## CONSORT 2010 mapping

- Item 8a: method used to generate the random allocation sequence
- Item 8b: type of randomization and details of any restriction
- Item 9: mechanism used to implement the allocation sequence and conceal assignment
- Item 10: who generated the sequence, who enrolled participants, and who assigned them

## Notes

- synthetic_demo_only
- replace every bracketed placeholder before use in a protocol
- this scaffold documents a statistical method; it is not clinical advice
- the seed commitment proves integrity only when the original seed is escrowed separately
