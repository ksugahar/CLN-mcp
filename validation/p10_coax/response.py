"""Small coax reference fixture for the P4 paired record."""
import math
import mpmath as mp
from validation.cln3d.coax_oracle import impedance


def evaluate(geometry, omega):
    a, b, h, sigma, mu = geometry
    with mp.workdps(70):
        drive = mp.mpc(0, omega)
        z = impedance(drive, a, b, h, sigma, mu)
        dc = impedance(0, a, b, h, sigma, mu)
        step = mp.mpf("1e-25")
        derivative = (impedance(step, a, b, h, sigma, mu) - dc) / step
    return dict(geometry=geometry, omega=omega, dc=float(dc),
                dcSlope=float(derivative), impedance=[float(z.real), float(z.imag)])


def static_reference(geometry):
    a, b, h, sigma, mu = geometry
    return (h/(math.pi*a*a*sigma), mu*h*(1/4+math.log(b/a))/(2*math.pi))
