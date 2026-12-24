"""Wang et al., FED 177 (2022) 113078, Table 4: ln(P/Pa) = A-B/T+C ln(T)."""

from h2iso._casadi import ca

_ABC = {
    "H2": (9.65496, 83.5177, 1.98042),
    "HD": (11.5827, 109.419, 1.57756),
    "HT": (12.7295, 123.995, 1.34440),
    "D2": (12.6317, 130.249, 1.38962),
    "DT": (14.2203, 147.349, 1.04950),
    "T2": (15.8148, 164.486, 0.707997),
}


def pvap_sx(temperature, species):
    a, b, c = _ABC[species]
    return ca.exp(a - b / temperature + c * ca.log(temperature))
