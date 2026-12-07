import light_data as ld
import planet_analysis as pl
import transit as ts
import candidate_selection as cs

from pathlib import Path
import numpy as np
import sqlite3

'''dbname = "kepler_data.db"

connect = sqlite3.connect(dbname)
cursor = connect.cursor()
'''
id = "010166274"
x1 = ld.load_data(id)

time, flux = ld.get_data(x1)
timedips, fluxdips, flattenedFlux = ts.rolling_median(time,flux,31,5)
print("Major Dips:",timedips)

diffs,test_t0 = ts.difference_dips(timedips)

test_times = []

print(diffs)
print(test_t0)

candidate_diffs = ts.estimate_multiples(diffs)
print(f"Processed Differences:\n{candidate_diffs}")

candidates = ts.detect_candidates(id,candidate_diffs,test_t0,time,flattenedFlux)


print(f"Possible Candidates:\n")
for i in candidates:
	print(i)

final_candidates = cs.select_candidates(candidates)
print("\nFinal Candidates:\n")
for i in final_candidates:
	print(i)


#phase, folded_flux = ts.phase_folding(time, flux, precise_period, optimized_t0)
#ld.visualize(phase,folded_flux,-0.5,0.5)


#id = 010187159, candidate = time:288.155

