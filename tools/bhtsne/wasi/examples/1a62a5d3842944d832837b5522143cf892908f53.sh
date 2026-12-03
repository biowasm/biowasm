# Place 12 samples in two dimensions from the expression of four genes: six samples express them weakly, six strongly
printf '#sample\tgeneA\tgeneB\tgeneC\tgeneD\nlow1\t0.65\t0.66\t1.2\t0.31\nlow2\t0.96\t0.32\t1.33\t1.06\nlow3\t1.41\t0.85\t1.12\t0.91\nlow4\t0.78\t1.04\t0.62\t0.89\nlow5\t1.21\t1.02\t0.88\t1.66\nlow6\t1.02\t0.82\t1.05\t0.84\nhigh1\t8.88\t8.89\t9.61\t9.01\nhigh2\t9.05\t9.2\t9.61\t8.93\nhigh3\t8.81\t9.74\t8.56\t8.89\nhigh4\t9.2\t9.69\t8.72\t8.27\nhigh5\t9.2\t8.84\t8.88\t9.14\nhigh6\t9.07\t9.09\t8.87\t9.39\n' > samples.snd

bhtsne -p 3 samples.snd
