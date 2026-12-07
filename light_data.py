from astropy.io import fits
from pathlib import Path
import matplotlib.pyplot as plt
import sqlite3
import numpy as np


def built_metaData(FolderName,dbName="kepler_data.db"):

	connect = sqlite3.connect(dbName)
	cursor = connect.cursor()
	cursor.execute("""
		CREATE TABLE IF NOT EXISTS targets (id INTEGER PRIMARY KEY,filePath TEXT UNIQUE,kic_id TEXT)
		""")
	connect.commit()

	dataset_folder = Path(FolderName)
	fits_files = list(dataset_folder.glob("*.fits"))

	print("Processing FITS files...")

	for filePath in fits_files:

		kic_id = filePath.stem.split('-')[0]
		kic_id = kic_id.replace("kplr","")
		try:
			cursor.execute(
				"INSERT INTO targets (filePath, kic_id) VALUES (?, ?)",(filePath, kic_id)
				)
		except Exception as e:
			print("Error:",e)

	connect.commit()
	connect.close()
	print("Processed successfully.")	

def load_data(kic_id,dbName="kepler_data.db"):

	connect = sqlite3.connect(dbName)
	cursor = connect.cursor()
	cursor.execute("SELECT filePath FROM targets WHERE kic_id = ?",(kic_id,))
	results = cursor.fetchall()
	connect.close()

	if results is None:
		print("Error: Data not Found")
		return
	
	lightcurves = []

	for result in results:
		filePath = result[0]
		with fits.open(filePath) as data:
			lightcurves.append(data[1].data)

	return lightcurves
	
def clean_data(time_data, flux_data):
    valid_mask = ~np.isnan(flux_data) & ~np.isnan(time_data)
    time_valid = time_data[valid_mask]
    flux_valid = flux_data[valid_mask]

    if np.any(valid_mask):
        median_flux = np.median(flux_valid)
        normalized_flux = flux_valid / median_flux
    else:
        return time_valid, flux_valid

    mad = np.median(np.abs(normalized_flux - 1.0))

    upper_limit = 1.0 + (2 * mad)
    lower_limit = 1.0 - (20 * mad)
    good_data_mask = (normalized_flux < upper_limit) & (normalized_flux > lower_limit)

    return time_valid[good_data_mask], normalized_flux[good_data_mask]

def get_data(data):
	total_time = []
	total_flux = []

	for l in data:
		time = l["TIME"]
		flux = l["PDCSAP_FLUX"]
		time,flux = clean_data(time,flux)
		total_time.extend(time)
		total_flux.extend(flux)
	total_time = np.array(total_time)
	total_flux = np.array(total_flux)

	order = np.argsort(total_time)
	total_time = total_time[order]
	total_flux = total_flux[order]
	return total_time,total_flux

def visualize(time,flux,windowStart,windowEnd):

	plt.figure(figsize=(13,4))
	plt.scatter(time,flux,s=15,color='red',edgecolor='black')
	plt.xlabel("Time")
	plt.ylabel("PDCSAP Flux")
	plt.title("Kepler Light Curve")
	plt.xlim(windowStart,windowEnd)
	plt.ylim(0.997,1.002)
	plt.show()


#built_metaData("Datasets")
#x1 = load_data("010187159")
#visualize(x1)




