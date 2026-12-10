# Verified 2D dimension-spectrum chain

| Step | Deleted digits D | a | b | Q cutoff | Prefix length | Upper ratio bound | Lower ratio bound |
|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | [] | 1.837954 | 2.000000 | 709 | 254 | 0.99652788 | -- |
| 2 | [] | 1.823789 | 1.837954 | 389 | 135 | 0.99660980 | 1.03250101 |
| 3 | [[1, -2]] | 1.796238 | 1.823789 | 377 | 132 | 0.99659729 | 1.01527688 |
| 4 | [[2, -1], [2, 0], [2, 1]] | 1.757280 | 1.796238 | 337 | 113 | 0.99657520 | 1.01450258 |
| 5 | [[1, -2], [1, 2], [2, -2], [2, 0], [2, 2]] | 1.703661 | 1.757280 | 289 | 93 | 0.99660779 | 1.02445056 |
| 6 | [[1, -1], [1, 1], [2, 0]] | 1.621053 | 1.703661 | 233 | 76 | 0.99650833 | 1.01205345 |
| 7 | [[1, -2], [1, -1], [1, 1], [1, 2], [2, -2], [2, -1], [2, 1], [2, 2]] | 1.458101 | 1.621053 | 169 | 46 | 0.99647814 | 1.03765169 |
| 8 | [[1, -2], [1, -1], [1, 0], [1, 1], [1, 2], [2, -2], [2, -1], [2, 0], [2, 1], [2, 2]] | 1.232000 | 1.458101 | 85 | 16 | 0.62265723 | 1.16051820 |

Upper ratio bounds are rounded upwards and lower ratio bounds downwards.
The first b=2 is an ambient bound; its certified interval is [a,h(E)].
Subsequent links have exact adjoining endpoints.
The terminal interval [0,1.232] completes the proof of DS(S_E)=[0,h(E)].
All pressure tests use the full N=64 rectangular grid. Cofinite lower tests retain |e|<32.
All norm-tail inequalities are verified for every subsequent index, including an analytic infinite completion.
