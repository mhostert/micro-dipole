# Digitised constraints

Copied from the `nu-dipole` repository (Vergani, Kamp, Diaz, Argüelles, Conrad,
Shaevitz, Uchida, *Phys. Rev. D* **104** (2021) 095005), which is where these
were digitised and where the unit conventions are defined.

| file | source | units as stored |
|---|---|---|
| `existing/NOMAD.txt` | NOMAD | m [MeV], d [GeV⁻¹]; multiply d by √2 |
| `existing/CHARM.txt` | CHARM-II | m [GeV], neutrino magnetic moment; multiply by `e²/2mₑ` |
| `existing/SN1987A.txt` | SN 1987A cooling | m [MeV], d [GeV⁻¹] |
| `existing/Gustafson_SK.dat` | Super-Kamiokande | m [GeV], d [MeV⁻¹] |
| `existing/Plestid_borexino.dat` | Borexino | m [GeV], d [MeV⁻¹] |
| `miniboone/*.txt` | MiniBooNE 95% CL preferred regions | m [MeV], d [GeV⁻¹] |
| `minerva/*.dat` | MINERvA 95% CL limits | m [MeV], d [GeV⁻¹] |

The conversions are applied in `bnb_dipole.limits.CONSTRAINT_SPECS`.

Note that `Gustafson_SK.dat` interleaves the lower and upper branches of its
boundary, so the points must be re-ordered before drawing —
`bnb_dipole.limits.close_region` does this in the same transformed coordinates
the original used.
