import numpy as np
from pathlib import Path

# ================= CONFIGURATION =================

GENERATE_DISKDIR = True   # diskDir file for AMI disk direction
GENERATE_6DOF    = True   # tabulated6DOFmotion file

OUTPUT = Path("createdFiles")

# Initial Orientation: The direction the disk faces at rest (Angle = 0).
INITIAL_DIR = np.array([1.0, 0.0, 0.0])

# Rotation axis and centre of rotation
AXIS   = np.array([0.0, 1.0, 0.0])  # rotation axis (will be normalised)
ORIGIN = np.array([0.0, 0.0, 0.0])  # centre of rotation (used for 6DOF)

# Linear displacement: zero for pure rotation.
# Edit _linear_displacement(t) below for time-varying translation.
LINEAR_DISPLACEMENT = np.array([0.0, 0.0, 0.0])

# Time vector
T_START = 0.0
T_END   = 2500
DT      = 0.01

# ------------------------------------------------------------------
# COMBINATIONS
#
# List of (amplitude_deg, freq_hz) pairs to generate.
# Each pair produces one diskDir and one movement file.
#
# Naming convention: A<amp>_F<freq>  where 'd' replaces the decimal point
#   (2.5°, 0.5 Hz) → A2d5_F0d5
#   (1.3°, 1.0 Hz) → A1d3_F1d0
#   (10.0°, 0.25 Hz) → A10d0_F0d25
# ------------------------------------------------------------------
#   Pitch amplitudes : 1.3, 2, 3, 5 → 4 values
#   Pitch frequencies: 0.013, 0.025, 0.05, 0.1 Hz → 4 values

COMBINATIONS = [
    # (amplitude_deg, freq_hz)
    # (0.0, 0.0),
    # (1.3,  0.005),
    # (1.3,  0.025),
    # (1.3,  0.035),
    # (1.3,  0.066),
    # (1.9,  0.025),
    # (5,  0.025),
    # (0.0, 0.000),   # Stp = 0.000 — baseline
    # (1.3, 0.013),   # Stp ≈ 0.295 — sub-critical, pulsating peak regime
    # (1.3, 0.025),   # Stp ≈ 0.566 — near/above threshold
    # (1.3, 0.035),   # Stp ≈ 0.793 — super-critical, meandering (Mian P.6)
    # (1.3, 0.066),   # Stp ≈ 1.496 — high super-critical (Chen range)
    # (1.9, 0.025),   # Stp ≈ 0.566 — amplitude sensitivity
    # (5,  0.025),
    # (1.3, 0.04),
    # (1.3, 0.007),
    (1.3, 0.031),     # Stp ≈ 0.7

]

# ================= HELPER FUNCTIONS =================

def _to_tag(value: float) -> str:
    """Convert a float to the 'd'-separated tag string.
    2.5 → '2d5',  0.5 → '0d5',  10.0 → '10d0',  0.25 → '0d25'
    """
    # Remove trailing zeros but keep at least one decimal digit
    s = f"{value:.10f}".rstrip('0')
    if s.endswith('.'):
        s += '0'
    return s.replace('.', 'd')


def _linear_displacement(t):
    """Return linear displacement vector at time t.
    Edit this function if you need time-varying translation."""
    return LINEAR_DISPLACEMENT.copy()


def generate_data(amplitude_deg, freq_hz):
    """
    Generate motion data for a single amplitude / frequency combination.

    theta(t) = amplitude_deg * sin(2*pi*freq_hz * t)   [degrees]
    """
    omega      = 2.0 * np.pi * freq_hz
    axis_unit  = AXIS / np.linalg.norm(AXIS)
    time_steps = np.arange(T_START, T_END + DT / 1000.0, DT)
    data = []

    for t in time_steps:
        theta_deg = amplitude_deg * np.sin(omega * t)
        theta_rad = np.radians(theta_deg)

        # diskDir: rotate INITIAL_DIR by theta around AXIS (Rodrigues' formula)
        k = axis_unit
        v = INITIAL_DIR
        disk_vec = (v * np.cos(theta_rad)
                    + np.cross(k, v) * np.sin(theta_rad)
                    + k * np.dot(k, v) * (1.0 - np.cos(theta_rad)))
        norm = np.linalg.norm(disk_vec)
        disk_vec = disk_vec if norm == 0 else disk_vec / norm

        # Rotation vector for 6DOF: axis * angle [degrees]
        rot_vec  = axis_unit * theta_deg
        lin_disp = _linear_displacement(t)

        data.append((t, disk_vec, lin_disp, rot_vec))

    return data

# ================= WRITERS =================

def write_diskdir(data, filename):
    """
    Writes diskDir table:
    (
        (time (vx vy vz))
        ...
    )
    """
    with open(filename, 'w') as f:
        f.write("(\n")
        for (t, disk_vec, lin_disp, rot_vec) in data:
            f.write(f"    ({t:.6g} ({disk_vec[0]:.6f} {disk_vec[1]:.6f} {disk_vec[2]:.6f}))\n")
        f.write(")\n")
    print(f"  [diskDir]  '{filename}' — {len(data)} entries")


def write_6dof(data, filename):
    """
    Writes tabulated6DOFmotion table:
    (
        (time ( (lx ly lz)  (rx ry rz) ))
        ...
    )
    where (lx ly lz) is the linear displacement vector [m]
    and   (rx ry rz) is the rotation vector axis * angle [degrees]
    """
    with open(filename, 'w') as f:
        f.write("(\n")
        for (t, disk_vec, lin_disp, rot_vec) in data:
            lx, ly, lz = lin_disp
            rx, ry, rz = rot_vec
            f.write(
                f"    ({t:.6g} "
                f"( ({lx:.6f} {ly:.6f} {lz:.6f})"
                f"  ({rx:.6f} {ry:.6f} {rz:.6f}) ))\n"
            )
        f.write(")\n")
    print(f"  [movement] '{filename}' — {len(data)} entries")

# ================= MAIN =================

if __name__ == "__main__":

    OUTPUT.mkdir(exist_ok=True)

    print("=" * 54)
    print(f"  Motion file generator")
    print(f"  Combinations: {len(COMBINATIONS)}")
    print(f"  Time: {T_START} → {T_END} s  |  dt = {DT} s  ({int((T_END - T_START)/DT + 1)} steps)")
    print("=" * 54)

    for amp, freq_hz in COMBINATIONS:
        af_tag = f"A{_to_tag(amp)}_F{_to_tag(freq_hz)}"
        omega  = 2.0 * np.pi * freq_hz

        print(f"\n  [{af_tag}]  amp={amp}°  freq={freq_hz} Hz  ω={omega:.5f} rad/s")

        data = generate_data(amp, freq_hz)

        if GENERATE_DISKDIR:
            write_diskdir(data, OUTPUT / f"diskDir_{af_tag}.dat")

        if GENERATE_6DOF:
            write_6dof(data, OUTPUT / f"movement_{af_tag}.dat")

    total = len(COMBINATIONS)
    files = total * (GENERATE_DISKDIR + GENERATE_6DOF)
    print(f"\n  Done — {files} file(s) written for {total} combination(s).")
    print("=" * 54)