"""Shared figure styling, privacy budgets, and network costs for the paper."""

import matplotlib.pyplot as plt

# Privacy budgets reported in every figure and table (user decision: 1/32 .. 4; eps = 8 is too
# large to be private for a single query).
EPSILONS = (2 ** -5, 2 ** -4, 2 ** -3, 2 ** -2, 0.5, 1, 2, 4)

# Network profiles: key -> (label, RTT in ms, uplink bandwidth in bit/s).
PROFILES = {
    "lan": ("LAN", 1, 1_000_000_000),
    "wan": ("WAN", 20, 20_000_000),
    "mobile": ("Mobile", 50, 10_000_000),
    "constrained-mobile": ("Constrained mobile", 100, 1_000_000),
}

# Unified long-format schema written by to_protocol_costs.py (one row per measurement).
COST_COLUMNS = (
    "role", "protocol", "d", "epsilon", "delta", "n-ser", "repeat",
    "client-time-ms", "prover-time-ms", "share-check-time-ms", "verifier-time-ms",
    "upload-bytes", "messages",
)


def transmission_ms(upload_bytes, messages, profile: str):
    """Network time: one RTT/2 per one-way message flight plus serialization delay."""
    _, rtt_ms, bandwidth = PROFILES[profile]
    return messages * rtt_ms / 2 + 8000 * upload_bytes / bandwidth


def epsilon_label(value: float, *, latex: bool = False) -> str:
    if latex and value < 1:
        return rf"\frac{{1}}{{{round(1 / value)}}}"
    return f"1/{round(1 / value):g}" if value < 1 else f"{value:g}"


def apply_style() -> None:
    plt.rcParams.update({
        "font.size": 28,
        "axes.labelsize": 32,
        "axes.titlesize": 32,
        "xtick.labelsize": 26,
        "ytick.labelsize": 26,
        "legend.fontsize": 26,
        "figure.titlesize": 30,
        "mathtext.fontset": "stix",
        "font.family": "serif",
        "font.serif": ["Times New Roman", "STIXGeneral", "DejaVu Serif"],
        "axes.grid": True,
        "grid.color": "0.85",
        "grid.linewidth": 0.8,
        "axes.axisbelow": True,
        "pdf.fonttype": 42,
    })
