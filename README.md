# Local Volume Database Explorer

Interactive 3D map of nearby galaxies: <https://local-volume-database-explorer.github.io>

Everything is in `index.html`, including the data. It shows 1,044 galaxies: 989 from the [Local Volume Database](https://github.com/apace7/local_volume_database) (LVDB) v1.1.3 and 55 from Tully et al. (2026). Under Layers, **Distances** switches between the revised distances (default) and the LVDB as published.

## Data manifest

| What | Where | Source |
|---|---|---|
| LVDB catalog, unmodified | `window.LVDB` in `index.html` | LVDB [v1.1.3](https://github.com/apace7/local_volume_database/releases/tag/v1.1.3), `comb_all.csv` and `data_input/*.yaml` |
| Revised distances and added galaxies | `window.LVX_DIST` in `index.html` | built from the two tables below |
| Tully et al. Table B1, 221 galaxies, distances as published | `tools/tully2026_tableB1.csv` | [Tully et al. 2026, ApJ 1013, 181](https://doi.org/10.3847/1538-4357/aebc8a), CC BY 4.0 |
| Distances replaced by hand, with reasons | `tools/literature_distances.csv` | papers listed under References |
| Imputed values for the MW, M31 and bright hosts | `imp` column of `window.LVDB` | papers listed under References |

SHA-256 of the `comb_all.csv` used: `3947d27f4fbe8f8fa1e03d21a7f863c7e323a996d92abc695e1f9384e716b592`

The references for each galaxy (distance, photometry, velocity and so on) are carried over from the LVDB and listed in its panel. The CSV export gives the distance reference, the distance source and the original LVDB distance.

## Revised distances

- **Tully et al. (2026)** replaces the LVDB distance where theirs is a TRGB distance and differs by more than 0.1 mag, about their stated 5% accuracy: IC 342, M51, NGC 55, NGC 253, NGC 3621, NGC 6946 and SagDIG.
- **Other papers** replace LVDB distances that the literature contradicts: NGC 1042, NGC 4151, NGC 4424 and UGC 7636. NGC 1042 is disputed, and UGC 7636 is placed at the distance of M49.
- **Companions:** NGC 5195 is placed at the distance of M51. Satellites with LVDB method `host` move with their host.
- **Added:** the 55 Table B1 galaxies that are not in LVDB v1.1.3. Of these, 16 do not have TRGB distances. Their stellar masses are from WISE W1 and typically run 0.3 dex below the LVDB's.
- **Zero point:** Table B1 distances are raised by 0.05 mag before use. They are that much nearer than the same team's earlier values, which most LVDB TRGB distances follow, and the paper does not explain the offset.

Luminosities, masses, sizes and separations are rescaled to the revised distances in the browser. The LVDB block itself is never edited.

## Updating to a new LVDB release

Download `comb_all.csv` from the LVDB release, check out the LVDB repository at the same tag, then:

```sh
pip install numpy pandas pyyaml astropy scipy
python tools/build_data.py --release v1.1.3 --comb comb_all.csv --yaml local_volume_database/data_input
```

Add `--check` to compare with `index.html` without writing. Galaxies that have since entered the LVDB are no longer added, but the hand-picked rows in `tools/literature_distances.csv` still override it, so check whether they are still needed. The imputed values exist only in `index.html`; the script copies them forward. Update the numbers and checksum in this file too.

## References

**Please cite the LVDB** if you use this: Pace 2025, OJAp 8, 142 ([doi](https://doi.org/10.33232/001c.144859), [arXiv:2411.07424](https://arxiv.org/abs/2411.07424)). Its releases are archived on [Zenodo](https://doi.org/10.5281/zenodo.14076714).

Distances:
- Tully et al. 2026, ApJ 1013, 181 ([doi](https://doi.org/10.3847/1538-4357/aebc8a), [arXiv:2611.07284](https://arxiv.org/abs/2611.07284)): revisions and added galaxies
- Yuan et al. 2020, ApJ 902, 26 ([doi](https://doi.org/10.3847/1538-4357/abb377)): NGC 4151, Cepheids
- Hatt et al. 2018, ApJ 861, 104 ([doi](https://doi.org/10.3847/1538-4357/aac9cc)): NGC 4424, TRGB
- Monelli & Trujillo 2019, ApJL 880, L11 ([doi](https://doi.org/10.3847/2041-8213/ab2fd2)): NGC 1042, Tully-Fisher
- Lee, Kim & Geisler 1997, AJ 114, 1824 ([doi](https://doi.org/10.1086/118608)): UGC 7636

Imputed values:
- Licquia & Newman 2015, ApJ 806, 96: MW stellar mass
- Sick et al. 2015, IAU Symp. 311, 82: M31 stellar mass
- Karachentsev et al. 2013, AJ 145, 101: HI masses, rotation speeds and line widths
