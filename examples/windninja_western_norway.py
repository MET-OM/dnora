"""Run the DNORA NORA3-to-WindNinja workflow at four western Norway sites.

Edit the WGS84 bounds below (west, south, east, north) to adjust each grid.
The Lysefjord preset is in Rogaland, east of Stavanger. For Lysefjord in
Vestland near Bergen, use (5.19, 60.15, 5.42, 60.25) instead.
"""

from windninja_nora3 import main


SITES = {
    "bergen": (5.16, 60.29, 5.50, 60.50),
    "bjornafjord": (5.10, 59.98, 5.72, 60.23),
    "lysefjord": (6.04, 58.90, 6.73, 59.12),
    "sulafjord": (5.94, 62.25, 6.25, 62.49),
}


if __name__ == "__main__":
    main(sites=SITES)