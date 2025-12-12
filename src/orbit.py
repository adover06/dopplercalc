import requests
import json
from math import sin, cos, radians, sqrt
from datetime import datetime, timezone
from sgp4.api import Satrec, jday
from dotenv import load_dotenv
import os

load_dotenv()

KEY = os.getenv("KEY")

try:
    with open('settings.json', 'r') as f:
        settings = json.load(f)
except FileNotFoundError:
    settings = {}

# Provide sensible defaults so the script won't crash if settings.json is missing or incomplete
_defaults = {
    "use_ipapi": False,
    "location": {"latitude": 0.0, "longitude": 0.0, "altitude": 0.0},
    "alternate_TLE": {
        # Example public-domain fallback TLE for ISS (may be stale but avoids crashes)
        "line1": "1 25544U 98067A   20344.91667824  .00001264  00000-0  29659-4 0  9996",
        "line2": "2 25544  51.6435  22.5838 0002399  39.6099 320.5994 15.49153471  3121"
    },
    "frequency_MHz": 145.800
}

# Normalize potential typos and fill missing keys
if "frequincy_MHz" in settings and "frequency_MHz" not in settings:
    settings["frequency_MHz"] = settings.pop("frequincy_MHz")

for k, v in _defaults.items():
    if k not in settings:
        settings[k] = v

# Ensure nested location keys exist
if "location" not in settings or not isinstance(settings["location"], dict):
    settings["location"] = _defaults["location"]
else:
    for lk, lv in _defaults["location"].items():
        if lk not in settings["location"]:
            settings["location"][lk] = lv

# Ensure alternate_TLE keys exist
if "alternate_TLE" not in settings or not isinstance(settings["alternate_TLE"], dict):
    settings["alternate_TLE"] = _defaults["alternate_TLE"]
else:
    for tk, tv in _defaults["alternate_TLE"].items():
        if tk not in settings["alternate_TLE"]:
            settings["alternate_TLE"][tk] = tv


def get_TLE():
    try:
        response = requests.get('https://live.ariss.org/iss.txt', timeout=10)
        tle_lines = response.text.strip().split('\n')
        for i in range(len(tle_lines)):
            if 'ISS (ZARYA)' in tle_lines[i]:
                return tle_lines[i + 1], tle_lines[i + 2]
        print("ISS TLE not found in the fetched data.")
        return None, None
    except requests.exceptions.RequestException as e:
        print(f"Error fetching TLE data: {e}")
        return None, None


def get_location():
    if settings.get("use_ipapi", False):
        try:
            # ipapi.co does not require an access_key in the common free endpoint; use a generic URL
            response = requests.get('https://ipapi.co/json/', timeout=10)
            data = response.json()
            # Try common keys returned by IP location services
            lat = data.get("latitude") or data.get("lat") or data.get("Latitude") or None
            lon = data.get("longitude") or data.get("lon") or data.get("Longitude") or None
            alt = data.get("altitude") or data.get("elevation") or 0.0
            if lat is None or lon is None:
                print("IP lookup succeeded but latitude/longitude not found; falling back to settings.location")
                return settings["location"]
            return {
                "latitude": float(lat),
                "longitude": float(lon),
                "altitude": float(alt)
            }
        except requests.exceptions.RequestException as e:
            print(f"Error fetching IP-based location: {e}; falling back to settings.location")
            return settings["location"]
        except (ValueError, TypeError):
            print("Invalid data from IP location service; falling back to settings.location")
            return settings["location"]
    else:
        return {
            "latitude": settings["location"]["latitude"],
            "longitude": settings["location"]["longitude"],
            "altitude": settings["location"]["altitude"]
        }


location_data = get_location()


OBS_LAT_DEG = float(location_data["latitude"])
OBS_LON_DEG = float(location_data["longitude"])
OBS_ALT_KM = float(location_data["altitude"])


TLE_OBJ = get_TLE()

if TLE_OBJ == (None, None):
    # Fallback TLE if fetching fails
    print("TLE FAILED, using DEFAULT")
    LINE1 = settings["alternate_TLE"]["line1"]
    LINE2 = settings["alternate_TLE"]["line2"]
else:
    print("TLE FETCHED SUCCESSFULLY")
    LINE1 = TLE_OBJ[0]
    LINE2 = TLE_OBJ[1]


F0_HZ = settings.get("frequency_MHz", 145.800) * 1e6
C_KM_PER_S = 299792.458


def latlon_to_ecef(lat_deg, lon_deg, alt_km=0.0, R_earth_km=6371.0):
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
    vy = omega * x
    vz = 0.0
    return vx, vy, vz


def dot(a, b):
    returnSum = 0.0
    for ai, bi in zip(a, b):
        returnSum += ai * bi
    return returnSum


def norm(v):
    return sqrt(dot(v, v))


def main():

    sat = Satrec.twoline2rv(LINE1, LINE2)
    now = datetime.now(timezone.utc)

    # include fractional seconds for better accuracy
    jd, fr = jday(now.year, now.month, now.day, now.hour, now.minute, now.second + now.microsecond / 1e6)

    error, r_sat, v_sat = sat.sgp4(jd, fr)
    if error != 0:
        print("SGP4 error code:", error)
        return

    #Compute observer position & velocity xyz in ECEF frame
    x_obs, y_obs, z_obs = latlon_to_ecef(OBS_LAT_DEG, OBS_LON_DEG, OBS_ALT_KM)
    vx_obs, vy_obs, vz_obs = observer_velocity_from_rotation(x_obs, y_obs, z_obs)

    r_obs = (x_obs, y_obs, z_obs)
    v_obs = (vx_obs, vy_obs, vz_obs)

    #Line-of-sight vector and relative velocity
    rho = [rs - ro for rs, ro in zip(r_sat, r_obs)]          # km
    v_rel = [vs - vo for vs, vo in zip(v_sat, v_obs)]        # km/s

    rho_norm = norm(rho)
    if rho_norm == 0:
        print("Error: satellite and observer at same position?")
        return

    v_radial = dot(rho, v_rel) / rho_norm  # km/s
    #Doppler shift calculation
    delta_f = -F0_HZ * (v_radial / C_KM_PER_S)  # Hz
    f_rx = F0_HZ + delta_f

    #output results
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
