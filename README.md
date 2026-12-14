# Heilbronn triangles in the unit square

Place *n* points in a square so that the smallest triangle formed by any three of them is as large as possible. This is the Heilbronn triangle problem. No general solution is known.

This repository is a numerical search for good point sets, from 5 to 40 points.

![16 points](figures/n16.svg)

## Results

The search was run without using anyone else's coordinates. It reaches the best known value for n = 5 to 14 and n = 16. It falls short for n = 15 and from n = 17 on, and is only at 68 to 80 % of the record from n = 29. It sets no new record and proves nothing: these are lower bounds.

| n | this search | best known | ratio | |
|---|---|---|---|---|
| 5 | 0.1924500897299 | 0.1924500897298752 | 100.000 % | matches, proven optimal |
| 6 | 0.1250000000000 | 0.125 | 100.000 % | matches, proven optimal |
| 7 | 0.0838590090075 | 0.0838590090075134 | 100.000 % | matches, proven optimal |
| 8 | 0.0723764243184 | 0.0723764243184441 | 100.000 % | matches, proven optimal |
| 9 | 0.0548759991709 | 0.0548759991708967 | 100.000 % | matches, proven optimal |
| 10 | 0.0465374195825 | 0.0465374195825417 | 100.000 % | matches |
| 11 | 0.0370370370370 | 0.0370370370370370 | 100.000 % | matches |
| 12 | 0.0325988586918 | 0.0325988586918196 | 100.000 % | matches, proven optimal |
| 13 | 0.0270199166691 | 0.0270199166691111 | 100.000 % | matches, proven optimal |
| 14 | 0.0243039796210 | 0.0243039796209924 | 100.000 % | matches |
| 15 | 0.0202387210291 | 0.0212105410054906 | 95.418 % | below |
| 16 | 0.0205278592375 | 0.0205278592375366 | 100.000 % | matches |
| 17 | 0.0159296611432 | 0.0172616770725236 | 92.283 % | below |
| 18 | 0.0150653988409 | 0.0155260599407024 | 97.033 % | below |
| 19 | 0.0129221126612 | 0.0139478620814845 | 92.646 % | below |
| 20 | 0.0129115556839 | 0.0129381967147270 | 99.794 % | below |
| 21 | 0.0105782838052 | 0.0114737607857012 | 92.195 % | below |
| 22 | 0.0092182887162 | 0.0107716568096426 | 85.579 % | below |
| 23 | 0.0085923383242 | 0.0097572897133147 | 88.061 % | below |
| 24 | 0.0086717957344 | 0.0091201430205135 | 95.084 % | below |
| 25 | 0.0070476703069 | 0.0082615945467249 | 85.306 % | below |
| 26 | 0.0065431217496 | 0.0078727073619120 | 83.111 % | below |
| 27 | 0.0059576869551 | 0.0071067113064077 | 83.832 % | below |
| 28 | 0.0064152636609 | 0.0069710862125253 | 92.027 % | below |
| 29 | 0.0048110007722 | 0.0063189027520053 | 76.137 % | below |
| 30 | 0.0045111456372 | 0.0060724163031245 | 74.289 % | below |
| 31 | 0.0042142198164 | 0.0058370688458137 | 72.198 % | below |
| 32 | 0.0045116191540 | 0.0058109022076319 | 77.641 % | below |
| 33 | 0.0037431940659 | 0.0051454883589888 | 72.747 % | below |
| 34 | 0.0034408153432 | 0.0049147200042451 | 70.010 % | below |
| 35 | 0.0033466087992 | 0.0045253317492868 | 73.953 % | below |
| 36 | 0.0035399612182 | 0.0044253631903237 | 79.993 % | below |
| 37 | 0.0028809656767 | 0.0041006646124615 | 70.256 % | below |
| 38 | 0.0026680009329 | 0.0038962674889439 | 68.476 % | below |
| 39 | 0.0026547654280 | 0.0037568885791146 | 70.664 % | below |
| 40 | 0.0027822864285 | 0.0036792559630152 | 75.621 % | below |

Best known values were read on 2026-12-14 from [the record tables at math.tejstead.com](https://math.tejstead.com/heilbronn/square/), which credit each author. "Matches" means equal to within a relative 1e-9. Areas are recomputed from the saved coordinates in exact rational arithmetic by `verify.py`.

## Method

1. Simulated annealing in C, often with an imposed symmetry.
2. Sequential linear programming to maximise the smallest area.
3. Move a few points at random and repeat.

Most runs used 3.5 minutes per value of n on 6 cores of an Apple M3. Large n clearly needs a better method. In short tests, parallel tempering with a softer energy did better; it is not included here.

## Run it

Needs Python 3 and a C compiler.

```
pip install -r requirements.txt
python3 search.py 10 --minutes 5
python3 verify.py
python3 draw.py
python3 -m unittest
```

Results are in `results/`, pictures in `figures/`. A saved result is only replaced by a better one.

Written with Claude Code. MIT licence.
