import numpy as np
from astropy.io import fits
import sqlite3


def get_radius(kic_id,dbName="kepler_data.db"):

	connect = sqlite3.connect(dbName)
	cursor = connect.cursor()
	cursor.execute("SELECT filePath FROM targets WHERE kic_id = ? LIMIT 1",(kic_id,))
	result = cursor.fetchone()
	connect.close()

	if result is None:
		print("Error: Data not Found")
		return
	filepath = result[0]

	with fits.open(filepath) as data:
		radius = data[0].header.get('RADIUS')

	return radius



def apparent_size(kic_id, brightnessDip):

	starRadius = get_radius(kic_id)
	planetRadius = starRadius * (brightnessDip ** 0.5)
	return planetRadius * 109.2

def star_planet_distance(massStar, orbitPeriod):

	G = 6.6743 * (10 ** -11)
	distance = np.cbrt(
		(G * massStar * (orbitPeriod ** 2))/(4 * (np.pi**2))
		)

	return distance

