import numpy as np
from scipy.ndimage import median_filter
from scipy import stats
import matplotlib.pyplot as plt
from collections import Counter
import planet_analysis as pl


def rolling_median(time, flux, windowSize, k):


	trend = median_filter(flux, size=windowSize, mode='nearest')

	flattenedFlux = flux/trend

	globalMed = np.median(flattenedFlux,axis=-1)
	mad = np.median(abs(flattenedFlux - globalMed))

	threshold = globalMed - (k * mad)
	dips = flattenedFlux < threshold

	flux_dips, time_dips = flux[dips], time[dips]

	return time_dips, flux_dips, flattenedFlux

def difference_dips(timeDips):

	differences = []
	t0 = []
	for i in range(len(timeDips)):
		for j in range(i+1,len(timeDips)):
			differences.append(abs(timeDips[i] - timeDips[j]))
			t0.append(timeDips[i])

	diffs = np.array(differences)
	t0 = np.array(t0)
	mask = diffs > 1
	diffs = diffs[mask]
	t0 = t0[mask]

	rounded_diffs = np.round(diffs,2)
	counts = Counter(rounded_diffs)
	most_common = []
	test_t0 = []
	for time,count in counts.most_common(10):
		mask = rounded_diffs == time
		times = t0[mask]
		most_common.append((time,count))
		test_t0.append(times)
	return most_common,test_t0

def phase_folding(time,flux,period,t0):

	#Formula = (time - t0)/period mod 1

	if period <= 0:
		return "Period can't be that."

	phase = (((time - t0)/period) + 0.5) % 1 - 0.5
	order = np.argsort(phase)
	phase = phase[order]
	folded_flux = flux[order]
	num_bins = 200 
    
	bin_means, bin_edges, _ = stats.binned_statistic(
	    phase, folded_flux, statistic='mean', bins=num_bins
	)
	bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2

	return bin_centers, bin_means

	'''plt.figure(figsize=(13,4))
	plt.scatter(phase, folded_flux, s=2, color='blue', alpha=0)
    
    # Plot the binned data on top (bold and visible)
	plt.scatter(bin_centers, bin_means, s=15, color='red', edgecolor='black')
    
	plt.xlabel("Phase")
	plt.ylabel("Normalized Flux")
	plt.title("Phase-Folded Light Curve with Binning")
	#plt.xlim(-0.05, 0.05)
	plt.show()'''

def find_precise_period(time, flattenedFlux, t0, rough_guess, search_width=0.3, steps=5000):
    test_periods = np.linspace(rough_guess - search_width, rough_guess + search_width, steps)
    
    best_period = rough_guess
    max_depth = 0
    
    print("Scanning for precision period...")

    bins = 100
    dt = time - t0
    
    for p in test_periods:
        phase = ((dt / p) + 0.5) % 1 - 0.5

        bin_index = ((phase + 0.5) * bins).astype(int)
        bin_index = np.clip(bin_index,0,bins - 1)
        
        bin_sums = np.bincount(bin_index,weights=flattenedFlux,minlength=bins)
        bin_counts = np.bincount(bin_index,minlength=bins)
        valid_bins = bin_counts > 5
        
        if np.any(valid_bins):

        	bin_means = bin_sums[valid_bins]/bin_counts[valid_bins]
        	baseline = np.nanmedian(bin_means)
        	deepest_point = np.nanmin(bin_means)
        	depth = baseline - deepest_point

        	if depth > max_depth:
        		max_depth = depth
        		best_period = p
            
    return best_period

def optimize_t0(time, flattenedFlux, rough_t0, period):
	
    cadence = 0.0208
    optimal_bins = int(period / cadence)
    
    phase = (((time - rough_t0) / period) + 0.5) % 1 - 0.5
    
    bin_means, bin_edges, _ = stats.binned_statistic(
        phase, flattenedFlux, statistic='mean', bins=optimal_bins
    )
    bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
    
    valid = ~np.isnan(bin_means)
    valid_means = bin_means[valid]
    valid_centers = bin_centers[valid]

    min_index = np.argmin(valid_means)
    phase_offset = valid_centers[min_index]
    precise_t0 = rough_t0 + (phase_offset * period)
    
    return precise_t0

def dip_depth_and_snr(time, flattenedFlux, t0, period):

	cadence = 0.02083
	bin_size = int(period/cadence)
	phase = (((time - t0) / period) + 0.5) % 1 - 0.5
    
	bin_means, bin_edges, _ = stats.binned_statistic(phase, flattenedFlux, statistic='mean', bins=bin_size)
	bin_centers = (bin_edges[:-1] + bin_edges[1:]) / 2
    
	out_of_transit = (bin_centers < -0.1) | (bin_centers > 0.1)
	baseline_bins = bin_means[out_of_transit]

	baseline = np.median(baseline_bins)
	noise = np.std(baseline_bins)


	in_transit = (bin_centers > -0.01) & (bin_centers < 0.01)
	trough_bins = bin_means[in_transit]
	trough = np.mean(np.sort(trough_bins)[:3])
	precise_depth = baseline - trough

	snr = precise_depth/noise
    
	return precise_depth,snr

def estimate_multiples(diffs, min_period=1, max_divisor=3):

	candidates = []

	for difference, count in diffs:
		multiples = []
		for divisor in range(1,max_divisor+1):

			candidate = np.round(difference/divisor ,2)
			if(candidate >= min_period):
				multiples.append(candidate)
		candidates.append(multiples)

	return (candidates)

	

def detect_candidates(id,candidate_diffs,test_t0,time,flattenedFlux):
	candidates = []

	for i in range(len(candidate_diffs)):
		SNR = 0
		ORBIT = 0
		DEPTH = 0
		BEST_T0 = 0
		for j in range(len(candidate_diffs[i])):

			test_period = candidate_diffs[i][j]
			
			for k in range(len(test_t0[i])):
				t0 = test_t0[i][k]

				precise_period = find_precise_period(time,flattenedFlux,t0,test_period)
				depth,snr = dip_depth_and_snr(time,flattenedFlux,t0,precise_period)

				if(snr > SNR):
					SNR = snr
					ORBIT = precise_period
					DEPTH = depth
					BEST_T0 = t0

		planet_size = pl.apparent_size(id,DEPTH)
		candidates.append({'candidate':i+1,'time':BEST_T0,'orbit':ORBIT,'size':planet_size,'snr':SNR})
	return candidates


