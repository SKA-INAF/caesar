import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import scipy.ndimage as ndi
from skimage import measure
import argparse
import sys
import os

def get_largest_valid_region_contour(mask):
	"""
	Given a boolean mask of valid (non-NaN) pixels,
	find the contour of the largest connected region.
	Returns a 2D array of (row, col) contour vertices.
	"""
	# Label connected components
	labeled, num_features = ndi.label(mask)
	if num_features == 0:
		raise ValueError("No valid (non-NaN) pixels found in image.")

	# Find largest component
	component_sizes = ndi.sum(mask, labeled, range(1, num_features + 1))
	largest_label = np.argmax(component_sizes) + 1
	largest_mask = (labeled == largest_label)

	# Find contours using marching squares (level=0.5 on binary mask)
	contours = measure.find_contours(largest_mask.astype(float), level=0.5)

	if not contours:
		raise ValueError("No contour found for the largest valid region.")

	# Pick the longest contour
	contour = max(contours, key=lambda c: len(c))
	return contour, largest_mask


def erode_mask(mask, erosion_pixels):
	"""
	Erode the binary mask inward by erosion_pixels pixels
	using a circular structuring element.
	"""
	# Build circular structuring element
	radius = erosion_pixels
	diameter = 2 * radius + 1
	y, x = np.ogrid[-radius:radius+1, -radius:radius+1]
	struct = (x**2 + y**2 <= radius**2)
	eroded = ndi.binary_erosion(mask, structure=struct)
	return eroded


def simplify_polygon(vertices, tolerance=2.0):
	"""
	Simplify a polygon using the Ramer-Douglas-Peucker algorithm.
	tolerance is in pixels.
	"""
	if len(vertices) < 3:
		return vertices

	def rdp_recursive(points, epsilon, start, end):
		if end <= start + 1:
			return [start]
		# Find point with max distance from line start->end
		d_max = 0
		index = start
		for i in range(start + 1, end):
			d = point_line_distance(points[i], points[start], points[end])
			if d > d_max:
				d_max = d
				index = i
		result = []
		if d_max > epsilon:
			result = rdp_recursive(points, epsilon, start, index)
			result += rdp_recursive(points, epsilon, index, end)
		else:
			result = [start]
		return result

	def point_line_distance(point, start, end):
		if np.allclose(start, end):
			return np.linalg.norm(point - start)
		n = np.abs(
			(end[0] - start[0]) * (start[1] - point[1]) -
			(start[0] - point[0]) * (end[1] - start[1])
		)
		d = np.sqrt((end[0] - start[0])**2 + (end[1] - start[1])**2)
		return n / d

	points = np.array(vertices)
	indices = rdp_recursive(points, tolerance, 0, len(points) - 1)
	indices.append(len(points) - 1)
	return points[sorted(set(indices))]


def contour_to_ds9_pixel(vertices_rc, output_file, simplify_tol=2.0):
	"""
	Write DS9 region file in IMAGE (pixel) coordinates.
	vertices_rc: array of (row, col) in 0-based pixel coords
	DS9 uses 1-based pixel coords (FITS convention).
	"""
	# Simplify
	simplified = simplify_polygon(vertices_rc, tolerance=simplify_tol)

	# Convert from (row, col) -> (x, y) with 1-based indexing
	# DS9: x = col+1, y = row+1
	xy = [(v[1] + 1, v[0] + 1) for v in simplified]

	with open(output_file, 'w') as f:
		f.write("# Region file format: DS9 version 4.1\n")
		f.write("global color=green dashlist=8 3 width=1 "
		        "font=\"helvetica 10 normal roman\" select=1 "
		        "highlite=1 dash=0 fixed=0 edit=1 move=1 delete=1 "
		        "include=1 source=1\n")
		f.write("image\n")
		coords_str = " ".join([f"{x:.2f},{y:.2f}" for x, y in xy])
		f.write(f"polygon({coords_str})\n")

	print(f"  Pixel region saved: {output_file} ({len(xy)} vertices)")


def contour_to_ds9_wcs(vertices_rc, wcs, output_file, simplify_tol=2.0):
	"""
	Write DS9 region file in WCS coordinates, auto-detecting the coordinate frame
	(equatorial FK5/ICRS or galactic).
	vertices_rc: array of (row, col) in 0-based pixel coords
	"""
	# Simplify
	simplified = simplify_polygon(vertices_rc, tolerance=simplify_tol)

	# Convert pixel (col, row) -> sky coords
	cols = simplified[:, 1]
	rows = simplified[:, 0]

	sky = wcs.pixel_to_world(cols, rows)

	# Detect coordinate frame from WCS
	frame = wcs.wcs.ctype[0].upper()

	if "GLON" in frame or "GLAT" in frame:
		# Galactic coordinates
		ds9_frame = "galactic"
		coords_str = " ".join(
			[f"{coord.l.deg:.6f},{coord.b.deg:.6f}" for coord in sky]
		)
	elif "RA" in frame or "DEC" in frame:
		# Equatorial coordinates - detect equinox
		equinox = wcs.wcs.equinox
		if equinox == 1950.0:
			ds9_frame = "fk4"
		else:
			ds9_frame = "fk5"  # Covers J2000 / ICRS
		coords_str = " ".join(
			[f"{coord.ra.deg:.6f},{coord.dec.deg:.6f}" for coord in sky]
		)
	elif "ELON" in frame or "ELAT" in frame:
		# Ecliptic coordinates
		ds9_frame = "ecliptic"
		coords_str = " ".join(
			[f"{coord.lon.deg:.6f},{coord.lat.deg:.6f}" for coord in sky]
		)
	else:
		# Fallback: try ra/dec, then l/b, then lon/lat
		print(f"  Warning: unrecognised CTYPE '{frame}', attempting fallback...")
		try:
			coords_str = " ".join(
				[f"{coord.ra.deg:.6f},{coord.dec.deg:.6f}" for coord in sky]
			)
			ds9_frame = "fk5"
		except AttributeError:
			try:
				coords_str = " ".join(
					[f"{coord.l.deg:.6f},{coord.b.deg:.6f}" for coord in sky]
				)
				ds9_frame = "galactic"
			except AttributeError:
				coords_str = " ".join(
					[f"{coord.lon.deg:.6f},{coord.lat.deg:.6f}" for coord in sky]
				)
				ds9_frame = "icrs"

	with open(output_file, 'w') as f:
		f.write("# Region file format: DS9 version 4.1\n")
		f.write("global color=cyan dashlist=8 3 width=1 "
		        "font=\"helvetica 10 normal roman\" select=1 "
		        "highlite=1 dash=0 fixed=0 edit=1 move=1 delete=1 "
		        "include=1 source=1\n")
		f.write(f"{ds9_frame}\n")
		f.write(f"polygon({coords_str})\n")

	print(f"  WCS region saved:   {output_file} ({len(simplified)} vertices, frame={ds9_frame})")

def main():
	parser = argparse.ArgumentParser(
		description="Generate DS9 region polygon from FITS mosaic border, "
		            "eroded inward by a configurable number of pixels."
	)
	parser.add_argument("fits_file", help="Input FITS image file")
	parser.add_argument(
		"--erosion", type=int, default=10,
		help="Number of pixels to erode inward from the mosaic border (default: 10)"
	)
	parser.add_argument(
		"--simplify", type=float, default=2.0,
		help="Polygon simplification tolerance in pixels (default: 2.0). "
		     "Higher = fewer vertices."
	)
	parser.add_argument(
		"--ext", type=int, default=0,
		help="FITS extension/HDU index to use (default: 0)"
	)
	parser.add_argument(
		"--out-pixel", type=str, default=None,
		help="Output pixel-coord region file (default: <input>_border_pixel.reg)"
	)
	parser.add_argument(
		"--out-wcs", type=str, default=None,
		help="Output WCS-coord region file (default: <input>_border_wcs.reg)"
	)

	args = parser.parse_args()

	base = os.path.splitext(args.fits_file)[0]
	out_pixel = args.out_pixel or f"{base}_border_pixel.reg"
	out_wcs   = args.out_wcs   or f"{base}_border_wcs.reg"

	print(f"Loading FITS: {args.fits_file}  (ext={args.ext})")
	with fits.open(args.fits_file) as hdul:
		hdu = hdul[args.ext]
		data = hdu.data
		header = hdu.header

	# Handle 3D/4D cubes (e.g. Stokes axis): squeeze to 2D
	if data.ndim > 2:
		data = np.squeeze(data)
		if data.ndim > 2:
			# Take first slice of remaining axes
			data = data[0]
		print(f"  Squeezed image to 2D shape: {data.shape}")
	else:
		print(f"  Image shape: {data.shape}")

	# Build valid pixel mask
	print("Building valid pixel mask (non-NaN, non-zero)...")
	mask = np.isfinite(data) & (data != 0)
	valid_count = np.sum(mask)
	print(f"  Valid pixels: {valid_count} / {data.size} "
	      f"({100*valid_count/data.size:.1f}%)")

	# Find contour of largest valid region
	print("Finding contour of largest valid region...")
	contour, largest_mask = get_largest_valid_region_contour(mask)
	print(f"  Raw contour vertices: {len(contour)}")

	# Erode inward
	print(f"Eroding mask inward by {args.erosion} pixels...")
	eroded_mask = erode_mask(largest_mask, args.erosion)
	eroded_count = np.sum(eroded_mask)
	print(f"  Valid pixels after erosion: {eroded_count}")

	# Find contour of eroded mask
	print("Finding contour of eroded mask...")
	eroded_contours = measure.find_contours(eroded_mask.astype(float), level=0.5)
	if not eroded_contours:
		raise ValueError(
			"No contour found after erosion. Try a smaller --erosion value."
		)
	eroded_contour = max(eroded_contours, key=lambda c: len(c))
	print(f"  Eroded contour vertices (raw): {len(eroded_contour)}")

	# Build WCS (use only 2 celestial axes for cubes)
	print("Building WCS...")
	wcs_full = WCS(header)
	wcs = wcs_full.celestial   # Always gives 2D sky WCS regardless of cube dims

	# Write pixel region
	print("Writing DS9 region files...")
	contour_to_ds9_pixel(eroded_contour, out_pixel, simplify_tol=args.simplify)
	contour_to_ds9_wcs(eroded_contour, wcs, out_wcs, simplify_tol=args.simplify)

	print("Done.")


if __name__ == "__main__":
	main()
