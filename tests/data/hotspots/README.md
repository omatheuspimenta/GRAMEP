# Hotspot window counts

One line of 500 space-separated counts: the number of mutation sites in windows
0..499 of 1 000 bases, all callable. Drawn with numpy `default_rng`:

| File | Background | Planted hotspots |
|---|---|---|
| `nb_background.txt` | negative binomial, mean 2, size 0.5 (seed 3007) | none |
| `nb_five_hotspots.txt` | negative binomial, mean 2, size 2 (seed 6007) | windows 50, 150, 250, 350, 450: Poisson, mean 40 |
