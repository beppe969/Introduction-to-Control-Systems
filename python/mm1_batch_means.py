"""Estimate the mean occupancy of an M/M/1 queue (Section 22.3.8).

Each output row gives the batch count, estimated occupancy, and endpoints of
its approximate 95% confidence interval. The analytical mean is 4 customers.
Only the Python standard library is needed.
"""

from random import Random
from math import sqrt
from statistics import mean, stdev

rng = Random(4711)
arrival, service = 0.8, 1.0
now, jobs, rate = 0.0, 0, arrival
event = rng.expovariate(rate)
areas = []
for end in range(1000, 21001, 1000):
    area = 0.0
    while event < end:
        area += jobs * (event - now)
        now = event
        if jobs == 0 or rng.random() < arrival / rate:
            jobs += 1
        else:
            jobs -= 1
        rate = arrival + (service if jobs else 0.0)
        event = now + rng.expovariate(rate)
    area += jobs * (end - now)
    areas.append(area)
    now = end

means = [a / 1000 for a in areas[1:]]
pairs = [(a+b)/2 for a, b in zip(means[::2], means[1::2])]
for sample, quantile in [(means, 2.0930), (pairs, 2.2622)]:
    avg = mean(sample)
    half = quantile * stdev(sample) / sqrt(len(sample))
    print(len(sample), round(avg, 2),
          round(avg - half, 2), round(avg + half, 2))
