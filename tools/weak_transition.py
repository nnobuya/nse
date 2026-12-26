"""Prepare effective allowed transitions from vacuum decay data."""

from dataclasses import dataclass
import math
import re

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit, loggamma

ME = 0.510998950
ALPHA = 1 / 137.035999084
HALF_LIFE_UNITS = {
    "ys": 1e-24, "zs": 1e-21, "as": 1e-18, "fs": 1e-15, "ps": 1e-12,
    "ns": 1e-9, "us": 1e-6, "ms": 1e-3, "s": 1, "m": 60,
    "h": 3600, "d": 86400, "y": 31557600,
}
MEASURED_BRANCHES = {
    "beta_minus": re.compile(r"(?:^|;)\s*B-=([0-9]+(?:\.[0-9]+)?)(?=\s|;|$)"),
    # NUBASE B+ includes atomic electron capture. e+ is the positron branch.
    "beta_plus": re.compile(r"(?:^|;)\s*e\+=([0-9]+(?:\.[0-9]+)?)(?=\s|;|$)"),
}



@dataclass(frozen=True)
class BetaInput:
    vacuum_rate: float
    source: str
    mean_neutrino: float | None = None


@dataclass(frozen=True)
class Transition:
    q_effective: float
    ft: float
    vacuum_rate: float
    source: str
    spectrum: str


def integrate(integrand, lo, hi):
    return quad(integrand, lo, hi, epsabs=0, epsrel=2e-9, limit=200)[0]


def coulomb_factor(w, p, mass, signed_charge):
    """Allowed relativistic Fermi function with the FFN I nuclear radius."""
    az = ALPHA * signed_charge
    gamma = math.sqrt(1 - az * az)
    y = az * w / p
    radius = 2.908e-3 * mass**(1 / 3)
    log_f = (
        math.log(2 * (1 + gamma)) + 2 * (gamma - 1) * math.log(2 * p * radius)
        + math.pi * y + 2 * loggamma(complex(gamma, y)).real
        - 2 * math.lgamma(2 * gamma + 1)
    )
    return math.exp(log_f)


def phase_space(q, mass, signed_charge, *, capture, kt=0.0, mu=0.0, neutrino_power=2):
    """Allowed phase space for a total-energy lepton, including FD occupation."""
    if capture:
        lo = max(1, -q / ME)
        hi = max(lo, mu / ME) + 60 * kt / ME
    else:
        lo, hi = 1, q / ME
        if hi <= lo:
            return 0.0

    def integrand(w):
        p = math.sqrt((w - 1) * (w + 1))
        neutrino = w + q / ME if capture else q / ME - w
        if capture:
            occupation = expit((mu - ME * w) / kt)
        elif kt > 0:
            occupation = expit((ME * w - mu) / kt)
        else:
            occupation = 1
        return coulomb_factor(w, p, mass, signed_charge) * w * p * neutrino**neutrino_power * occupation

    return integrate(integrand, lo, hi)


def beta_transition(q_nuclear, mass, signed_charge, inputs):
    if q_nuclear <= ME:
        raise ValueError("A closed ground-state branch has no effective ft")
    q_effective = q_nuclear
    spectrum = "ground_state_endpoint"
    if inputs.mean_neutrino is not None:
        def mean_neutrino(q):
            numerator = phase_space(q, mass, signed_charge, capture=False, neutrino_power=3)
            area = phase_space(q, mass, signed_charge, capture=False)
            return ME * numerator / area

        threshold = ME + 1e-5
        if threshold < q_nuclear and 0 < inputs.mean_neutrino < mean_neutrino(q_nuclear):
            if mean_neutrino(threshold) < inputs.mean_neutrino:
                q_effective = brentq(lambda q: mean_neutrino(q) - inputs.mean_neutrino, threshold, q_nuclear)
                spectrum = "matched_vacuum_mean_neutrino_energy"
        if spectrum == "ground_state_endpoint":
            spectrum = "ground_state_endpoint_mean_outside_range"

    vacuum_phase = phase_space(q_effective, mass, signed_charge, capture=False)
    ft = math.log(2) * vacuum_phase / inputs.vacuum_rate
    return Transition(q_effective, ft, inputs.vacuum_rate, inputs.source, spectrum)


def measured_beta_decays(path):
    rates = {channel: {} for channel in MEASURED_BRANCHES}
    with path.open() as source:
        for line in source:
            if line.startswith("#") or line[7:8] != "0":
                continue
            half_life = line[69:78].strip()
            unit = line[78:80].strip()
            if unit not in HALF_LIFE_UNITS or not re.fullmatch(r"\d+(?:\.\d+)?", half_life):
                continue
            for channel, pattern in MEASURED_BRANCHES.items():
                match = pattern.search(line[119:].strip())
                if not match:
                    continue
                branching = float(match[1]) / 100
                if 0 < branching <= 1 and float(half_life) > 0:
                    key = int(line[:3]), int(line[4:7])
                    rates[channel][key] = BetaInput(
                        math.log(2) * branching / (float(half_life) * HALF_LIFE_UNITS[unit]), "NUBASE2020",
                    )
    return rates


def theory_beta_minus(path, source_id, elements):
    rates = {}
    with path.open() as source:
        for line in source:
            columns = line.split()
            if not columns or not columns[0][0].isalpha():
                continue
            match = re.fullmatch(r"([a-z]+)(\d+)", columns[0], re.I)
            if not match or match[1].lower() not in elements:
                continue
            key = int(match[2]), elements[match[1].lower()]
            half_life = float(columns[1])
            if half_life > 0 and math.isfinite(half_life):
                mean = float(columns[3]) if source_id == "Marketin2016" else None
                rates[key] = BetaInput(math.log(2) / half_life, source_id, mean)
    return rates
