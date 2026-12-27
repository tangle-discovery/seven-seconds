"""What the bus capacitors really hold: Murata's own curve of capacitance against voltage, used by brake.py and surge.py.
GRM32EC72A106KE05 (10 uF, 100 V, X7S, 1210), Product Search Data Sheet, last updated 08/10/2021, page 3, "DC bias characteristics", 25 C, 1 V AC.
Read off the picture in that sheet by its pixels (320 x 168 pixels for 100 V x 120 %), good to about 1 % of the nominal value. The curve is typical: the maker gives no worst line for it."""
import numpy as np
SHEET = "https://search.murata.co.jp/Ceramy/image/img/A01X/G101/ENG/GRM32EC72A106KE05-01.pdf"; WHERE = "Murata Product Search Data Sheet GRM32EC72A106KE05, page 3, DC bias characteristics, read by pixels to about 1 %"
CURVE = {0: 0, 2: -.2, 5: -3.6, 8: -9.6, 10: -13.9, 12.5: -20.0, 15: -26.1, 20: -37.5, 25: -47.1, 30: -55.0, 35: -61.4, 40: -66.4, 45: -70.7, 48: -73.6, 50: -74.3, 55: -77.1, 60: -80.0, 65: -81.4, 70: -83.6, 75: -85.0, 80: -85.7, 90: -87.1, 98: -88.6}   # V: change in %
EACH = 10e-6
_v = np.linspace(0, 98, 1961); _k = 1 + np.interp(_v, list(CURVE), list(CURVE.values())) / 100
_q = np.concatenate([[0], np.cumsum((_k[1:] + _k[:-1]) / 2 * np.diff(_v))]); _e = np.concatenate([[0], np.cumsum((_k[1:] * _v[1:] + _k[:-1] * _v[:-1]) / 2 * np.diff(_v))])
left = lambda V: float(np.interp(V, _v, _k))                      # share of the nominal value that is there at V
charge = lambda V: float(np.interp(V, _v, _q))                    # coulombs in one nominal farad charged to V
energy = lambda V: float(np.interp(V, _v, _e))                    # joules in the same
mean = lambda a, b: (charge(b) - charge(a)) / (b - a)             # share that counts between two voltages
def reaches(V, joules, C0):
    """Voltage of C0 nominal farads at V after joules more are pushed in; 98 at the end of the curve."""
    return float(np.interp(energy(V) + joules / C0, _e, _v))
if __name__ == "__main__":
    print({V: round(left(V), 3) for V in (6, 12, 38, 42, 48, 54.6, 60, 80)}, "250 uF at 48 V:", round(250 * left(48), 1), "uF,", round(250e-6 * energy(48) * 1000), "mJ")
