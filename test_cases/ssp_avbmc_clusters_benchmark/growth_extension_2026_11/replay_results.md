# AVBMC checkpoint reruns

| Case | Completion marker | Graph mismatch | Last analyzed sweep | Mean A+B per qualifying bonded cluster | Largest AVBMC component |
| --- | --- | --- | ---: | ---: | ---: |
| retry_1to1_av40_295k_seed356 | yes | no | 300000 | 81.127 | 926 |
| replay_1to1_av40_100k_seed356 | no | yes | 299000 | 59.453 | 912 |

The 295,000-sweep restart uses a new RNG stream; only the 100,000-sweep replay matches the failed run's initial checkpoint and seed.
