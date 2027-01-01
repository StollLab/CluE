"""Reference values for the gCCE and CCE of each coherence transfer pathway.

This program calculates the stimulated echo pi/2 - 0.4 us - pi/2 - tau - pi/2 -
0.4 us of an electron with three protons, at the orders 1 and 2 of the cluster
correlation expansion (CCE). It uses only physical constants and numpy, and no
CluE code. The tests int_test_stimulated_echo_reference (gCCE) and
int_test_cce_stimulated_echo_reference (CCE) in
tests/test_coherence_pathways.rs hold the printed values.

Usage: python3 stimulated_echo_pathways.py      (needs numpy)

Method:
- The initial state is the product of the thermal state of the electron, without
  its unpolarized part 1/2, and exp(-H_bath/kT)/Z of the protons of the cluster.
- The pulses are ideal, exp(-i pi/2 S_y), in the frame that rotates at the
  electron frequency. This is the convention of CluE for an electron (<upper|P|
  lower> = -1/sqrt(2)). Pulses of the opposite sense change the sign of a, and
  V/a by up to 4e-5, since the hyperfine coupling is not only secular.
- A pathway is one element |k><b| of the electron density matrix after each
  pulse. The ket and the bra are propagated separately with the Hamiltonian of
  the electron and the cluster, and are projected onto k and b after each pulse.
- For each pathway, the cluster signals are divided by the signal of the electron
  alone and by the auxiliary signals of the subclusters; the CCE is the product
  of the auxiliary signals and the signal of the electron alone. Pathways
  without a signal of the electron alone are left out. The sum over the pathways
  is divided by the zero-delay amplitude a.
- CCE (method = "cce") differs in one point: the electron is not part of the
  clusters. The protons evolve with H_bath + m_S (A_zx I_x + A_zy I_y + A_zz I_z),
  with the m_S of the electron level, separately for the ket and the bra. The
  pulses give each pathway a weight, which multiplies the bath signal. The
  electron is on resonance with the rotating frame, so it has no phase.
"""
import itertools

import numpy as np

# CODATA 2018 (SI units).
PLANCK = 6.62607015e-34
BOLTZMANN = 1.380649e-23
BOHR_MAGNETON = 9.2740100783e-24
MU0_OVER_4PI = 1.0e-7
ELECTRON_G = 2.00231930436
PROTON_GAMMA = 2.6752218744e8  # rad/s/T

FIELD = 1.2  # T, along z
TEMPERATURE = 50.0  # K
FIXED_DELAY = 0.4e-6  # s
TAUS = [0.0, 0.25e-6, 0.5e-6, 1.0e-6]  # s
PROTONS = np.array([[2.2, 1.0, 1.5], [3.3, -0.4, 1.9], [1.4, 2.4, 2.3]])*1e-10
MAX_ORDER = 2

# The spin operators Sx, Sy, Sz. Index 0 is m = +1/2, the upper level of the
# electron.
SPIN = [np.array([[0, 1], [1, 0]], complex)/2,
        np.array([[0, -1j], [1j, 0]])/2,
        np.array([[1, 0], [0, -1]], complex)/2]
S_PLUS = np.array([[0, 1], [0, 0]], complex)


def embed(operator, position, number_spins):
    """Return the operator of one spin in the space of all spins."""
    return np.kron(np.kron(np.eye(2**position), operator),
                   np.eye(2**(number_spins - position - 1)))


def dipolar_tensor(r):
    """Return (3 n n^T - 1)/r^3 for the vector r = |r| n."""
    distance = np.linalg.norm(r)
    n = r/distance
    return (3*np.outer(n, n) - np.eye(3))/distance**3


def bilinear(tensor, spins_a, spins_b):
    """Return the sum over ij of T_ij A_i B_j."""
    return sum(tensor[i, j]*spins_a[i] @ spins_b[j]
               for i in range(3) for j in range(3))


def bath_hamiltonian(cluster, spins):
    """Return the Zeeman and dipolar terms (Hz) of the protons in `cluster`,
    whose spin operators are `spins`."""
    gamma = PROTON_GAMMA/(2*np.pi)
    ham = np.zeros((1, 1), complex) if not spins else 0*spins[0][0]
    for i, p in enumerate(cluster):
        ham = ham - gamma*FIELD*spins[i][2]
        for j in range(i):
            tensor = (-MU0_OVER_4PI*gamma**2*PLANCK
                      * dipolar_tensor(PROTONS[p] - PROTONS[cluster[j]]))
            ham = ham + bilinear(tensor, spins[i], spins[j])
    return ham


def hamiltonian(cluster):
    """Return the Hamiltonian (Hz) of the electron and the protons."""
    number = 1 + len(cluster)
    electron = [embed(s, 0, number) for s in SPIN]
    protons = [[embed(s, i, number) for s in SPIN] for i in range(1, number)]
    ham = ELECTRON_G*BOHR_MAGNETON*FIELD/PLANCK*electron[2]
    if protons:
        ham = ham + bath_hamiltonian(cluster, protons)
    for p, spins in zip(cluster, protons):
        # The electron moment is antiparallel to its spin.
        tensor = (MU0_OVER_4PI*ELECTRON_G*BOHR_MAGNETON*PROTON_GAMMA/(2*np.pi)
                  * dipolar_tensor(PROTONS[p]))
        ham = ham + bilinear(tensor, electron, spins)
    return ham


def thermal_state(ham):
    """Return exp(-h H/kT)/Z for H in Hz."""
    energies, vectors = np.linalg.eigh(ham)
    weights = np.exp(-PLANCK*(energies - energies.min())
                     / (BOLTZMANN*TEMPERATURE))
    return (vectors*(weights/weights.sum())) @ vectors.conj().T


def electron_state():
    """Return the thermal state of the electron without its part 1/2."""
    return thermal_state(hamiltonian([])) - np.eye(2)/2


def pulse():
    """Return exp(-i pi/2 S_y)."""
    return np.cos(np.pi/4)*np.eye(2) - 2j*np.sin(np.pi/4)*SPIN[1]


def cluster_signal(cluster, pathway, tau):
    """Return the raw signal of the electron and the protons in `cluster` for
    one pathway: Tr[S+ K rho B^dagger] with the propagators K and B of the ket
    and the bra."""
    identity = np.eye(2**len(cluster))
    energies, vectors = np.linalg.eigh(hamiltonian(cluster))
    frequency = ELECTRON_G*BOHR_MAGNETON*FIELD/PLANCK

    def evolution(t):
        return (vectors*np.exp(-2j*np.pi*energies*t)) @ vectors.conj().T

    def in_lab_frame(operator, t):
        """Transform an operator that is fixed in the rotating frame."""
        rotation = np.diag(np.exp(-2j*np.pi*frequency*t*np.array([0.5, -0.5])))
        return np.kron(rotation @ operator @ rotation.conj().T, identity)

    bath_spins = [[embed(s, i, len(cluster)) for s in SPIN]
                  for i in range(len(cluster))]
    state = np.kron(electron_state(),
                    thermal_state(bath_hamiltonian(cluster, bath_spins)))

    ket = np.eye(2*len(identity), dtype=complex)
    bra = ket.copy()
    time = 0.0
    for (k, b), delay in zip(pathway, [FIXED_DELAY, tau, FIXED_DELAY]):
        project_k, project_b = [
            np.kron(np.diag(np.eye(2)[level]), identity) for level in (k, b)]
        u_pulse, u_delay = in_lab_frame(pulse(), time), evolution(delay)
        ket = u_delay @ project_k @ u_pulse @ ket
        bra = u_delay @ project_b @ u_pulse @ bra
        time += delay
    return np.trace(in_lab_frame(S_PLUS, time) @ ket @ state @ bra.conj().T)


def pathway_weight(pathway):
    """Return the amplitude of one pathway of the electron alone: the product of
    the matrix elements of the pulses, the initial state, and S+."""
    u = pulse()
    k, b = pathway[0]
    weight = (u @ electron_state() @ u.conj().T)[k, b]
    for m, n in pathway[1:]:
        weight = weight*u[m, k]*u[n, b].conj()
        k, b = m, n
    return weight*S_PLUS[b, k]


def secular_cluster_signal(cluster, pathway, tau):
    """Return the CCE signal of the protons in `cluster` for one pathway, with
    its weight: Tr[K rho B^dagger] with the propagators K and B of the protons
    for the ket and the bra."""
    spins = [[embed(s, i, len(cluster)) for s in SPIN]
             for i in range(len(cluster))]
    bath = bath_hamiltonian(cluster, spins)
    hyperfine = 0*bath
    for p, operators in zip(cluster, spins):
        tensor = (MU0_OVER_4PI*ELECTRON_G*BOHR_MAGNETON*PROTON_GAMMA/(2*np.pi)
                  * dipolar_tensor(PROTONS[p]))
        hyperfine = hyperfine + sum(tensor[2, j]*operators[j] for j in range(3))

    def evolution(level, t):
        m_s = [0.5, -0.5][level]
        energies, vectors = np.linalg.eigh(bath + m_s*hyperfine)
        return (vectors*np.exp(-2j*np.pi*energies*t)) @ vectors.conj().T

    ket = np.eye(len(bath), dtype=complex)
    bra = ket.copy()
    for (k, b), delay in zip(pathway, [FIXED_DELAY, tau, FIXED_DELAY]):
        ket = evolution(k, delay) @ ket
        bra = evolution(b, delay) @ bra
    return (pathway_weight(pathway)
            * np.trace(ket @ thermal_state(bath) @ bra.conj().T))


def cce_signals(pathway, tau, amplitude, cluster_signal):
    """Return the signals of the orders 1 to MAX_ORDER for one pathway, or None
    if the electron alone has no signal. `cluster_signal` is the function for
    the signal of one cluster."""
    bare = cluster_signal([], pathway, tau)
    if abs(bare) < 1e-8*abs(amplitude):
        return None
    signals = []
    product = bare
    auxiliary = {}
    for size in range(1, MAX_ORDER + 1):
        for cluster in itertools.combinations(range(len(PROTONS)), size):
            value = cluster_signal(list(cluster), pathway, tau)/bare
            for subsize in range(1, size):
                for subcluster in itertools.combinations(cluster, subsize):
                    value /= auxiliary[subcluster]
            auxiliary[cluster] = value
            product *= value
        signals.append(product)
    return np.array(signals)


def main():
    # Without delays, the three pulses act at once.
    pulses = pulse() @ pulse() @ pulse()
    amplitude = np.trace(S_PLUS @ pulses @ electron_state() @ pulses.conj().T)

    elements = list(itertools.product(range(2), repeat=2))
    print(f"zero-delay amplitude a = {amplitude.real:.10f}")
    every = list(itertools.product(elements, repeat=3))
    # ["+", "-", "-"]: "+" is |upper><lower|, and index 0 is the upper level.
    plus, minus = (0, 1), (1, 0)
    for name, pathways, cluster_function in [
            ("gCCE, all pathways", every, cluster_signal),
            ("CCE, all pathways", every, secular_cluster_signal),
            ('CCE, pathway ["+", "-", "-"]', [(plus, minus, minus)],
             secular_cluster_signal)]:
        print(name)
        print("tau (us)  Re(V/a), order 1  Re(V/a), order 2  pathways")
        for tau in TAUS:
            signals = [cce_signals(pathway, tau, amplitude, cluster_function)
                       for pathway in pathways]
            signals = [s for s in signals if s is not None]
            order_1, order_2 = sum(signals).real/amplitude.real
            print(f"{tau*1e6:8.2f}  {order_1:16.8f}  {order_2:16.8f}"
                  f"  {len(signals):8d}")


if __name__ == "__main__":
    main()
