#!/usr/bin/env python3
"""Check finite localization, allocation and pilot certificates for spectral readout."""

from __future__ import annotations

import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.stats import binom


def median_cdf(energies, clock_size, thresholds, interface, repeats=5, spacing=None):
    clock = np.arange(clock_size) / clock_size
    if interface == "evolution":
        phases = 0.5 - energies / 4
        decoded = np.clip(2 - 4 * clock, -1, 1)
    else:
        phases = np.arccos(energies) / (2 * np.pi)
        decoded = np.cos(2 * np.pi * clock)
    if spacing is not None:
        decoded = -1 + spacing * np.rint((decoded + 1) / spacing)

    offset = phases[:, None] - clock
    wrapped = (offset + 0.5) % 1 - 0.5
    probabilities = (np.sinc(clock_size * wrapped) / np.sinc(wrapped)) ** 2
    np.testing.assert_allclose(probabilities.sum(axis=1), 1, rtol=0, atol=4e-12)
    order = np.argsort(decoded)
    cumulative = np.cumsum(probabilities[:, order], axis=1)
    cumulative = np.pad(cumulative, ((0, 0), (1, 0)))
    indices = np.searchsorted(decoded[order], thresholds, side="right")
    return binom.sf(repeats // 2, repeats, np.clip(cumulative[:, indices], 0, 1))


def correction_moments(energies, masses, level, interface):
    clock_size = 2**level
    spacing = 1 / clock_size
    thresholds = -1 + spacing * (np.arange(2 * clock_size) + 0.5)
    fine = median_cdf(energies, clock_size, thresholds, interface, spacing=spacing)
    coarse = median_cdf(energies, clock_size // 2, thresholds, interface, spacing=spacing)
    conditional_straddling = fine * (1 - coarse) + coarse * (1 - fine)
    retained = masses @ conditional_straddling
    fine_marginal, coarse_marginal = masses @ fine, masses @ coarse
    reset = fine_marginal * (1 - coarse_marginal) + coarse_marginal * (1 - fine_marginal)
    return {
        "integrated_retained_second_moment": float(spacing * retained.sum()),
        "integrated_retained_root_second_moment": float(spacing * np.sqrt(retained).sum()),
        "integrated_reset_second_moment": float(spacing * reset.sum()),
    }


def localization_examples():
    results = {}
    diffuse_energies = np.linspace(-0.99, 0.99, 1025)
    diffuse_masses = np.full(len(diffuse_energies), 1 / len(diffuse_energies))
    for interface in ("evolution", "block_encoding"):
        levels = {}
        for level in (5, 7, 9):
            spacing = 2.0**-level
            clustered_energies = np.array([-0.4023, 0.127, 0.127 + spacing / 16])
            clustered_masses = np.array([0.51, 0.48, 0.01])
            clustered = correction_moments(clustered_energies, clustered_masses, level, interface)
            diffuse = correction_moments(diffuse_energies, diffuse_masses, level, interface)
            local_root = clustered["integrated_retained_root_second_moment"]
            diffuse_root = diffuse["integrated_retained_root_second_moment"]
            assert local_root < 20 * spacing
            assert diffuse_root > 0.9 * math.sqrt(spacing)
            assert clustered["integrated_reset_second_moment"] > 0.20
            levels[str(level)] = {
                "clustered": clustered,
                "diffuse": diffuse,
                "clustered_root_moment_over_spacing": local_root / spacing,
                "diffuse_root_moment_over_root_spacing": diffuse_root / math.sqrt(spacing),
            }
        results[interface] = levels
    return results


def allocation_examples():
    rows = []
    for levels, windows, leakage in [(12, 1, 0), (24, 2, 0.002), (48, 32, 0.01), (48, 2**52, 1)]:
        coarse_levels = min(levels, max(1, (windows - 1).bit_length()))
        fine_levels = levels - coarse_levels
        weights = [min((level + 1) ** 2, coarse_levels) for level in range(1, coarse_levels + 1)]
        weights.extend(
            math.sqrt(windows * 2.0 ** -(coarse_levels + offset))
            + leakage * min((offset + 1) ** 2, fine_levels)
            for offset in range(1, fine_levels + 1)
        )
        time_factor = sum(weights)
        copy_factor = sum(weight * 2.0**-level for level, weight in enumerate(weights, 1))
        profile_factor = 1 + coarse_levels**2 + leakage * fine_levels**2
        assert time_factor < 4 * profile_factor
        assert copy_factor < 25
        rows.append({
            "levels": levels,
            "windows": windows,
            "leakage": leakage,
            "normalized_time_before_rounding": time_factor,
            "normalized_copies_before_rounding": copy_factor,
            "profile_factor": profile_factor,
        })
    return rows


def pilot_example(interface):
    """Compute a certificate on the spectrum of a three-site Hubbard sector."""
    chain_adjacency = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], dtype=float)
    identity = np.eye(3)
    onsite = np.diag(identity.ravel())
    hamiltonian = 4 * onsite - np.kron(chain_adjacency, identity) - np.kron(identity, chain_adjacency)
    energies = np.linalg.eigvalsh(hamiltonian) / 7
    masses = np.full(energies.size, 0.08 / (energies.size - 2))
    masses[[1, -2]] = 0.51, 0.41

    width = 1 / 32
    edges = np.linspace(-1, 1, 65)
    # Interior edges belong to the upper bin, as in the mathematical partition.
    upper = np.nextafter(edges[1:-1], -np.inf)
    cdf = masses @ median_cdf(energies, 512, upper, interface, repeats=15)
    probabilities = np.diff(np.r_[0, cdf, 1])
    top = np.argsort(probabilities, kind="stable")[-2:]
    centers = (edges[top] + edges[top + 1]) / 2
    covered = np.any(np.abs(energies[:, None] - centers) <= 1.5 * width, axis=1)
    true_leakage = masses[~covered].sum()
    pilot_mass = probabilities[top].sum()

    tail_budget = 0.002
    low_thresholds = energies - width
    high_thresholds = energies + width
    underflow = np.diag(median_cdf(energies, 512, low_thresholds, interface, repeats=15))
    overflow = 1 - np.diag(median_cdf(energies, 512, high_thresholds, interface, repeats=15))
    largest_tail = max(underflow + overflow)
    assert largest_tail < tail_budget
    pilot_certificate = (1 - pilot_mass + tail_budget) / (1 - tail_budget)
    assert 0.03 < true_leakage < pilot_certificate < 0.12
    return {
        "normalized_eigenvalues": energies.tolist(),
        "weighted_input_law": masses.tolist(),
        "bin_width": width,
        "pilot_top_bins": top.tolist(),
        "maximum_conditional_tail": float(largest_tail),
        "true_outlying_mass": float(true_leakage),
        "pilot_outlying_mass_certificate": float(pilot_certificate),
    }


def main():
    if not __debug__:
        raise RuntimeError("Run without -O or PYTHONOPTIMIZE to enable verification assertions.")
    default_path = Path(__file__).resolve().parent / "results" / "clustered_spectra_validation.json"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=default_path)
    output = parser.parse_args().output
    report = {
        "scope": "Finite Dirichlet-kernel checks, allocation factors and exact pilot marginal examples.",
        "localization": localization_examples(),
        "allocation": allocation_examples(),
        "pilot": {interface: pilot_example(interface) for interface in ("evolution", "block_encoding")},
        "all_checks_passed": True,
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Clustered spectral readout checks passed: {output}")


if __name__ == "__main__":
    main()
