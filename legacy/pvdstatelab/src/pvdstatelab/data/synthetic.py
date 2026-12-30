"""Reproducible noisy synthetic observations from the forward model."""

from __future__ import annotations

from collections.abc import Iterable, Sequence

import numpy as np
import pandas as pd

from pvdstatelab.data.cases import CHANNEL_INFO, DEFAULT_NOISE
from pvdstatelab.data.protocols import Protocol
from pvdstatelab.physics.parameters import BergParameters
from pvdstatelab.solver.dynamic import simulate_protocol

ALL_CHANNELS = ("p_Pa", "rel_flux", "oes")


def noise_sigma(channel: str, values, noise: dict[str, dict[str, float]] | None = None):
    """Per-point Gaussian noise standard deviation (relative + absolute floor)."""
    noise = DEFAULT_NOISE if noise is None else noise
    cfg = noise.get(channel, DEFAULT_NOISE[channel])
    rel = float(cfg.get("relative", 0.0))
    absolute = float(cfg.get("absolute", 0.0))
    value = np.asarray(values, dtype=float)
    return np.sqrt((rel * np.abs(value)) ** 2 + absolute**2)


def generate_synthetic_observations(
    params: BergParameters,
    protocols: Sequence[Protocol],
    *,
    channels: Iterable[str] = ALL_CHANNELS,
    noise: dict[str, dict[str, float]] | None = None,
    seed: int = 42,
    include_truth: bool = False,
    method: str = "LSODA",
    rtol: float = 1.0e-8,
) -> pd.DataFrame:
    """Simulate protocols, add independent Gaussian noise and return a wide table."""
    channels = list(channels)
    for channel in channels:
        if channel not in CHANNEL_INFO:
            raise ValueError(f"Unknown observation channel {channel!r}")
    noise = DEFAULT_NOISE if noise is None else noise
    rng = np.random.default_rng(int(seed))
    frames: list[pd.DataFrame] = []
    for protocol in protocols:
        sim = simulate_protocol(params, protocol, method=method, rtol=rtol)
        data: dict[str, object] = {
            "protocol_id": protocol.name,
            "dataset": protocol.dataset,
            "q_init_sccm": protocol.initial_q_sccm,
            "initial_branch": protocol.initial_branch,
            "time_s": sim.time_s,
            "q_sccm": sim.q_sccm,
        }
        for channel in channels:
            truth = sim.observations[channel]
            sigma = noise_sigma(channel, truth, noise)
            data[channel] = truth + rng.normal(0.0, sigma)
            if include_truth:
                data[f"{channel}_true"] = truth
                data[f"{channel}_sigma"] = sigma
        frames.append(pd.DataFrame(data))
    return pd.concat(frames, ignore_index=True)
