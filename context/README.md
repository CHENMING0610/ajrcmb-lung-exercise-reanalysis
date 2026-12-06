# Context analyses for Supplement Tables S1 and S10

The wheel-running branch refits the contrasts from public mouse lung RNA counts. The atlas branch audits the displayed cross-sectional localization summaries from frozen cell-type UMI totals. Neither branch supplies independent validation of the rat training contrast.

Run from the repository root. The first command requires R and edgeR. The second uses the Python 3 standard library.

```sh
Rscript --vanilla context/S1_mouse_wheel/run.R context/S1_mouse_wheel replay/s1
python3 context/S10_lung_atlas/audit.py replay/s10
```

- [Table S1 mouse exercise and housing contrast](S1_mouse_wheel/README.md)
- [Table S10 lung reference localization](S10_lung_atlas/README.md)
