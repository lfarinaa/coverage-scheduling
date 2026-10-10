# Parameters and what they stand for

Every number in the code is a placeholder until a source is listed here. Bibliography keys are in
[references/bibliography.bib](references/bibliography.bib). "To verify" means it came from a search snippet and has not been read in the paper.

| Input | Value now | Stands for | Source / status |
|---|---|---|---|
| CTA field of view | 2.0 deg radius in tests | Circular tile used by tilepy (`obspar.FOV` is the radius of the disc) | **To check** in the tilepy CTA configuration and the CTAO papers: LST, MST and SST differ (about 4.5, 8 and 10 deg diameter, from memory) |
| Athena X-IFU field of view | not used yet | 5 arcmin equivalent diameter | [athenaFov] search snippet, to verify |
| Athena WFI field of view | not used yet | 40 x 40 arcmin | [athenaFov] search snippet, to verify |
| `slewRate`, `settleTime` | 1 deg/s, 5 s in tests | Telescope slew model | **Placeholder.** CTA LST slews 180 deg in about 20 s (from memory). Athena values to find |
| `exposure` | 60 s in tests | Time per tile | **Placeholder** |
| Example map areas | 50, 1000, 5000 deg^2 (90%) | Compact, banana, ring events | Placeholder shapes, sizes typical of LVK ([singer2014lvk], to verify) |
| Tile candidates | HEALPix nside 32 centres (1.8 deg spacing) | Where a tile may be centred | Placeholder, tilepy uses its own reduced nside |

## Open decisions

- **Figure of merit.** Covered probability of the sky map is the first one. Candidates: detection probability (coverage times the chance
  that the source is visible, depends on distance and the flux decay), coverage with revisits, time to reach a given coverage.
- **Tile set or order.** v0 keeps tilepy's tile set and optimises only the order. The real gain needs the selection to know about slews.
