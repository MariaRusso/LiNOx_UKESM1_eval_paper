import numpy as np
def area_km2(lat,lon):
    # Earth's radius in km
    R = 6371.0
    # Earth's Surface in km
    S = 5.100656e+8

    N = len(lat)
    M = len(lon)

    # Convert to radians
    lat_rad = np.deg2rad(lat)
    lon_rad = np.deg2rad(lon)

    # Compute latitude edges (halfway between points)
    lat_edges = np.zeros(N + 1)
    lat_edges[1:-1] = 0.5 * (lat_rad[1:] + lat_rad[:-1])
    lat_edges[0] = lat_rad[0] - 0.5 * (lat_rad[1] - lat_rad[0])
    lat_edges[-1] = lat_rad[-1] + 0.5 * (lat_rad[-1] - lat_rad[-2])

    # Compute longitude edges
    lon_edges = np.zeros(M + 1)
    lon_edges[1:-1] = 0.5 * (lon_rad[1:] + lon_rad[:-1])
    lon_edges[0] = lon_rad[0] - 0.5 * (lon_rad[1] - lon_rad[0])
    lon_edges[-1] = lon_rad[-1] + 0.5 * (lon_rad[-1] - lon_rad[-2])

    # Compute the delta lambda (same for each longitude cell)
    delta_lambda = np.diff(lon_edges)  # Shape (M,)
    delta_phi = np.diff(lat_edges)     # Shape (N,)

    # Create 2D meshgrids for integration
    delta_lambda_2d, delta_phi_2d = np.meshgrid(delta_lambda, delta_phi)
    lat_mid_rad = np.deg2rad(lat)
    sin_phi_2d = np.meshgrid(np.ones(M), np.sin(lat_mid_rad))[1]

    # Compute area for each grid cell
    area = R**2 * delta_lambda_2d * delta_phi_2d * np.cos(lat_mid_rad[:, np.newaxis])

    # Take absolute value to ensure all areas are positive
    area = np.abs(area)  # Shape: (N, M)

    # Rescale area to match real Earth's Surface
    cf=np.sum(area)/S
    area=area/cf

    return area

