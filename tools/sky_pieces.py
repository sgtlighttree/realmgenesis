"""Cuts pieces of real sky out of weather satellite pictures, for `rg-pipeline/src/clouds.rs`.

    python3 tools/sky_pieces.py <folder for the downloads> [names to make, else all]

Writes `crates/rg-pipeline/assets/sky/<name>.jpg` and the table `crates/rg-pipeline/src/sky_pieces.rs`.
A piece says how much its clouds hide, 0 to 255, seen from straight above (orthographic). The clear sea,
the sun's angle and its mirror on the water are taken out. Pieces from the south are mirrored, so all
turn as in the north, with the pole at the top.

Pictures: GOES-West and GOES-East (NOAA) and VIIRS (NASA/NOAA), served by NASA's Global Imagery Browse
Services (GIBS), part of the Earth Observing System Data and Information System (EOSDIS). Free to use.
GIBS keeps GOES pictures for about 90 days only: later these need other days.
"""
import datetime, os, subprocess, sys
import numpy as np
from PIL import Image
from scipy.ndimage import gaussian_filter, map_coordinates, percentile_filter, zoom

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = ROOT + '/crates/rg-pipeline/assets/sky'
WMS = ('https://gibs.earthdata.nasa.gov/wms/epsg4326/best/wms.cgi?SERVICE=WMS&REQUEST=GetMap&VERSION=1.3.0'
       '&FORMAT=image/jpeg&CRS=EPSG:4326&STYLES=')
RADIUS_KM = 6371.0
SKY_KM, SKY_PX = 4400, 640
STORM_KM, STORM_PX = 2300, 512

# Day and time (UTC, 2026) of the GOES-West pictures, and the middles (latitude, longitude) cut from each.
WEST = {
    '09-24T21:00': [(-38, -148), (-19, -120), (37, -147)],
    '09-28T21:00': [(-38, -148), (-38, -114)],
    '10-02T21:00': [(-38, -116), (5, -148)],
    '10-14T21:00': [(-38, -116), (37, -147)],
    '10-18T21:00': [(-28, -128), (12, -145)],
    '10-22T21:00': [(-38, -148), (-38, -116), (8, -150)],
    '10-26T21:00': [(-38, -148), (-38, -116), (7, -148)],
    '10-30T21:00': [(-19, -118), (9, -140)],
    '11-03T21:00': [(-37, -143), (-17, -118), (9, -145)],
    '11-07T21:00': [(-38, -116), (9, -152), (37, -147)],
    '11-11T21:00': [(-38, -148), (6, -140)],
    '11-19T21:00': [(-38, -148), (-19, -120), (12, -142)],
    '11-23T21:00': [(-38, -148), (9, -150), (34, -146)],
    '11-27T21:00': [(28, -148), (-19, -120)],
    '12-01T21:00': [(-38, -148), (24, -148)],
    '12-05T21:00': [(-38, -112), (9, -146)],
    '12-09T21:00': [(-38, -130), (9, -146)],
    '12-13T21:00': [(-38, -112), (24, -150)],
    '12-17T21:00': [(18, -145)],
    '12-21T21:00': [(-38, -116), (24, -148)],
}
# Typhoons: day, satellite, middle of the picture, and the eye in it (x and y, 0 to 1).
STORMS = {
    'goni': ('2020-10-31', 'SNPP', 14.3, 127.5, .523, .48),
    'goni-young': ('2020-10-30', 'SNPP', 15.3, 131, .527, .467),
    'mangkhut': ('2018-09-12', 'SNPP', 14, 133.5, .562, .501),
    'surigae': ('2021-04-17', 'SNPP', 12.5, 128, .575, .544),
    'noru': ('2022-09-24', 'NOAA20', 15.7, 125, .565, .501),
    'haima': ('2016-10-18', 'SNPP', 15.5, 128, .595, .533),
    'meranti': ('2016-09-12', 'SNPP', 18.3, 126.5, .555, .523),
    'hagibis': ('2019-10-08', 'SNPP', 18.8, 143, .512, .56),
    'nanmadol': ('2022-09-16', 'NOAA20', 23.5, 137, .453, .491),
    'yutu': ('2018-10-26', 'SNPP', 16.5, 142, .418, .491),
    'halong': ('2019-11-05', 'SNPP', 19, 151, .518, .493),
    'wutip': ('2019-02-24', 'SNPP', 13.5, 141, .528, .512),
}


def fetch(path, layer, time, box, size):
    if not os.path.exists(path):
        url = f'{WMS}&LAYERS={layer}&TIME={time}&BBOX={",".join(map(str, box))}&WIDTH={size[0]}&HEIGHT={size[1]}'
        subprocess.run(['curl', '-sSf', '-m', '120', '-o', path, url], check=True)
    return Image.open(path)


def unit(lat, lon):
    return np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat) + 0 * lon], -1)


def clear_sea(light, step, wide):
    """What the sea without clouds looks like around each place: the lowest values over a wide window."""
    small = light[::step, ::step]
    return small, gaussian_filter(percentile_filter(small, 4, size=(wide, wide)), wide / 3.4)


def as_large(small, like):
    return zoom(small, (like.shape[0] / small.shape[0], like.shape[1] / small.shape[1]), order=1)


def goes_west(folder, day):
    time = datetime.datetime.strptime('2026-' + day, '%Y-%m-%dT%H:%M')
    image = fetch(f'{folder}/w{day[:5]}.jpg', 'GOES-West_ABI_Band2_Red_Visible_1km', time.strftime('%Y-%m-%dT%H:%M:%SZ'),
                  (-60, -180, 60, -80), (2500, 3000))
    shown = np.asarray(image.convert('L'), np.float32) / 255
    h, w = shown.shape
    lat = np.radians(60 - (np.arange(h) + .5) / h * 120)[:, None]
    lon = np.radians(-180 + (np.arange(w) + .5) / w * 100)[None]
    noon = np.radians(-(time.hour + time.minute / 60 - 12) * 15)
    tilt = np.radians(-23.44 * np.cos(2 * np.pi * (time.timetuple().tm_yday + 10) / 365))
    up = np.clip(np.sin(lat) * np.sin(tilt) + np.cos(lat) * np.cos(tilt) * np.cos(lon - noon), .12, 1)
    light = shown ** 2 / up ** .85  # The picture shows the square root of the light.
    small, sea = clear_sea(light, 25, 17)
    # The sun's mirror on the water, half way between the places below the sun and below the satellite.
    mirror = unit(np.array(tilt), np.array(noon)) + unit(np.array(0.), np.radians(np.array(-137.2)))
    mirror /= np.linalg.norm(mirror)
    far = np.degrees(np.arccos(np.clip(unit(lat[::25], lon[:, ::25]) @ mirror, -1, 1)))
    share = np.clip((25 - far) / 9, 0, 1)
    glare = 1.12 * gaussian_filter(percentile_filter(small, 42, size=(9, 9)), 1.5) + .02
    sea += (np.clip(glare, sea, .3) - sea) * share * share * (3 - 2 * share)
    return light, as_large(sea, light), (60, -180, 25, 25)


def viirs(folder, name):
    day, satellite, lat, lon, _, _ = STORMS[name]
    image = fetch(f'{folder}/{name}.jpg', f'VIIRS_{satellite}_CorrectedReflectance_TrueColor', day,
                  (lat - 15, lon - 16, lat + 15, lon + 16), (1280, 1200))
    # Land is green and brown, haze over the sea is blue: only clouds are bright in every color.
    shown = np.asarray(image.convert('RGB'), np.float32).min(-1)
    # The curve NASA draws these pictures with, backwards.
    light = np.interp(shown, [0, 110, 160, 210, 240, 255], np.array([0, 30, 60, 120, 190, 255]) / 255)
    _, sea = clear_sea(light, 12, 21)
    return light, as_large(sea, light), (lat + 15, lon - 16, 40, 40)


def cut(picture, lat, lon, km, px):
    light, sea, (top, left, per_lat, per_lon) = picture
    a, o = np.radians(lat), np.radians(lon)
    middle = unit(np.array(a), np.array(o))
    east = np.array([-np.sin(o), np.cos(o), 0])
    north = np.cross(middle, east)
    k = ((np.arange(px) + .5) / px - .5) * km / RADIUS_KM
    x, y = np.meshgrid(k, -k)
    at = x[..., None] * east + y[..., None] * north + np.sqrt(1 - x * x - y * y)[..., None] * middle
    lats = np.degrees(np.arcsin(at[..., 2]))
    lons = np.degrees(np.arctan2(at[..., 1], at[..., 0]))
    lons = np.where(lons > lon + 180, lons - 360, np.where(lons < lon - 180, lons + 360, lons))
    where = [(top - lats) * per_lat - .5, (lons - left) * per_lon - .5]
    cell = km / px / (111.2 / per_lat)
    if cell > 1.2:
        light = gaussian_filter(light, .42 * cell)
    light, sea = (map_coordinates(t, where, order=1, mode='nearest') for t in (light, sea))
    cloud = np.clip((light - 1.12 * sea - .006) / (1 - sea), 0, 1)
    hides = 1.03 * (1 - np.exp(-3.8 * cloud)) * (.78 + .22 * cloud)
    return hides[::-1] if lat < 0 else hides


def main():
    folder, wanted = sys.argv[1], sys.argv[2:]
    os.makedirs(OUT, exist_ok=True)
    rows = []

    def keep(name, lat, make, km, px, storm):
        path = f'{OUT}/{name}.jpg'
        if not wanted or name in wanted:
            Image.fromarray((np.clip(make(), 0, 1) * 255).round().astype(np.uint8)).save(path, quality=74, optimize=True)
        rows.append(f'    Piece {{ jpeg: include_bytes!("../assets/sky/{name}.jpg"), lat: {abs(lat):.1f}, km: {km:.1f}, typhoon: {str(storm).lower()} }},')

    for day, middles in WEST.items():
        picture = None
        for lat, lon in middles:
            name = f'w{day[:5]}{"s" if lat < 0 else "n"}{abs(lat)}-{abs(lon)}'
            if picture is None and (not wanted or name in wanted):
                picture = goes_west(folder, day)
            keep(name, lat, lambda: cut(picture, lat, lon, SKY_KM, SKY_PX), SKY_KM, SKY_PX, False)
    for name, (_, _, lat, lon, x, y) in STORMS.items():
        eye = (lat + 15 - 30 * y, lon - 16 + 32 * x)
        keep(name, eye[0], lambda: cut(viirs(folder, name), *eye, STORM_KM, STORM_PX), STORM_KM, STORM_PX, True)
    with open(ROOT + '/crates/rg-pipeline/src/sky_pieces.rs', 'w') as f:
        f.write('//! Pieces of real sky for `clouds`. Written by `tools/sky_pieces.py`, which says where they come from.\n\n'
                'use crate::clouds::Piece;\n\n#[rustfmt::skip]\npub(crate) const PIECES: &[Piece] = &[\n' + '\n'.join(rows) + '\n];\n')


main()
