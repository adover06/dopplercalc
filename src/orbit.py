import requests
from math import sin, cos, radians, sqrt
from datetime import datetime, timezone
from sgp4.api import Satrec, jday
KEY = "6867267a39633e00491e8f3fc8208309"


def get_TLE():
    try:
        response = requests.get(f'https://live.ariss.org/iss.txt')
        tle_lines = response.text.strip().split('\n')
        for i in range(len(tle_lines)):
            if 'ISS (ZARYA)' in tle_lines[i]:
                return tle_lines[i+1], tle_lines[i+2]
        print("ISS TLE not found in the fetched data.")
        return None, None
    except requests.exceptions.RequestException as e:
        print(f"Error fetching TLE data: {e}")
        return None, None

def get_location_by_ip():
    try:
        response = requests.get(f'https://ipapi.co/json?access_key={KEY}')
        data = response.json()
        return data
    except requests.exceptions.RequestException as e:
        print(f"Error fetching IP-based location: {e}")
        return None

#location_data = get_location_by_ip()

#print(location_data)

OBS_LAT_DEG = float("-45")    
OBS_LON_DEG = float("-116")  
OBS_ALT_KM  = 0.0     #Using 0 for simplicity

# 1) Put the latest ISS TLE here (from live.ariss.org, celestrak, etc.)

TLE_OBJ = get_TLE()
if TLE_OBJ == (None, None):
    # Fallback TLE if fetching fails
    print("TLE FAILED, using DEFAULT")
    TLE_OBJ = [
        "1 25544U 98067A   24076.54791667  .00016717  00000+0  10270-3 0  9006",
        "2 25544  51.6432 307.1234 0007417  85.4321 274.7890 15.50012345678901"
    ]
else:
    print("TLE FETCHED SUCCESSFULLY")
    LINE1 = TLE_OBJ[0]
    LINE2 = TLE_OBJ[1]


F0_HZ = 145.800e6  # 145.800 MHz

C_KM_PER_S = 299792.458


def latlon_to_ecef(lat_deg, lon_deg, alt_km=0.0, R_earth_km=6371.0):
    """
    Convert latitude, longitude, altitude to Earth-centered XYZ (ECEF-like).
    lat, lon in degrees. alt in km.
    """
    phi = radians(lat_deg)
    lam = radians(lon_deg)
    r = R_earth_km + alt_km

    x = r * cos(phi) * cos(lam)
    y = r * cos(phi) * sin(lam)
    z = r * sin(phi)

    return x, y, z


def observer_velocity_from_rotation(x, y, z, omega=7.2921159e-5):
    """
    Approximate observer velocity due to Earth's rotation.
    Uses v = Ω × r with Ω = (0, 0, omega).
    Input x, y, z in km, output vx, vy, vz in km/s.
    """
    vx = -omega * y
    vy =  omega * x
    vz = 0.0
    return vx, vy, vz


def dot(a, b):
    return sum(ai * bi for ai, bi in zip(a, b))


def norm(v):
    return sqrt(dot(v, v))


def main():
    # 1) Build satellite from TLE
    sat = Satrec.twoline2rv(LINE1, LINE2)

    # 2) Get current UTC time
    now = datetime.now(timezone.utc)
    jd, fr = jday(now.year, now.month, now.day, now.hour, now.minute, now.second)

    # 3) Propagate ISS position & velocity with SGP4
    # r_sat, v_sat are in TEME frame, units: km and km/s
    error, r_sat, v_sat = sat.sgp4(jd, fr)
    if error != 0:
        print("SGP4 error code:", error)
        return

    # 4) Compute observer position & velocity (ECEF-style)
    x_obs, y_obs, z_obs = latlon_to_ecef(OBS_LAT_DEG, OBS_LON_DEG, OBS_ALT_KM)
    vx_obs, vy_obs, vz_obs = observer_velocity_from_rotation(x_obs, y_obs, z_obs)

    r_obs = (x_obs, y_obs, z_obs)
    v_obs = (vx_obs, vy_obs, vz_obs)

    # 5) Line-of-sight vector and relative velocity
    rho = [rs - ro for rs, ro in zip(r_sat, r_obs)]          # km
    v_rel = [vs - vo for vs, vo in zip(v_sat, v_obs)]        # km/s

    rho_norm = norm(rho)
    if rho_norm == 0:
        print("Error: satellite and observer at same position?")
        return

    # 6) Radial velocity (positive = moving away)
    v_radial = dot(rho, v_rel) / rho_norm  # km/s

    # 7) Doppler shift
    delta_f = -F0_HZ * (v_radial / C_KM_PER_S)  # Hz
    f_rx = F0_HZ + delta_f

    # 8) Print nicely
    #print("Time (UTC):", now.isoformat(timespec="seconds"))
    #print()
    #print("Observer lat, lon, alt:", OBS_LAT_DEG, OBS_LON_DEG, OBS_ALT_KM, "km")
    print("Observer position (km): x={:.1f}, y={:.1f}, z={:.1f}".format(*r_obs))
    print("Observer velocity (km/s): vx={:.5f}, vy={:.5f}, vz={:.5f}".format(*v_obs))
    print()
    print("ISS position (km): x={:.1f}, y={:.1f}, z={:.1f}".format(*r_sat))
    print("ISS velocity (km/s): vx={:.5f}, vy={:.5f}, vz={:.5f}".format(*v_sat))
    print()
    print("Slant range ρ (km): {:.1f}".format(rho_norm))
    print("Radial velocity v_r (km/s): {:.5f}".format(v_radial))
    print()
    print("Doppler shift Δf: {:+.1f} Hz".format(delta_f))
    print("Received frequency f_rx: {:.4f} MHz".format(f_rx / 1e6))


if __name__ == "__main__":
    main()
