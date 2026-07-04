import numpy as np
from scipy.optimize import root_scalar
from scipy.integrate import solve_ivp
from scipy.spatial.distance import pdist
import matplotlib.pyplot as plt
from Bio.PDB import PDBParser
import warnings
import os

# Suppress biological parser warnings for clean output
warnings.filterwarnings("ignore")

class ProteinEngine8e6:
    def __init__(self, pdb_filepath):
        self.pdb_filepath = pdb_filepath
        self.distances = None
        self.u_val = None
        self.t_unfold = None
        
    def extract_distances(self):
        """Extract pairwise distances of C-alpha atoms from PDB."""
        parser = PDBParser()
        structure = parser.get_structure("protein", self.pdb_filepath)
        
        # Extract C-alpha coordinates
        ca_coords = []
        for model in structure:
            for chain in model:
                for residue in chain:
                    if 'CA' in residue:
                        ca_coords.append(residue['CA'].get_coord())
            break # Only use the first model
            
        ca_coords = np.array(ca_coords)
        if len(ca_coords) < 2:
            raise ValueError("Not enough C-alpha atoms found.")
            
        # Compute condensed distance matrix
        self.distances = pdist(ca_coords)
        return self.distances

    def _harmonic_sum(self, v, k_max=30):
        """Truncated harmonic sum S(v) = sum(k^-v)."""
        k = np.arange(1, k_max + 1)
        return np.sum(k ** (-v))

    def _gtcm_c2(self, u):
        """Theoretical squared coefficient of variation from GTCM."""
        S_u = self._harmonic_sum(u)
        S_u1 = self._harmonic_sum(u + 1)
        S_u2 = self._harmonic_sum(u + 2)
        
        numerator = u * (u + 1) * S_u2 * S_u
        denominator = (u**2) * (S_u1**2)
        return (numerator / denominator) - 1.0

    def compute_compactness_u(self):
        """Solve for topological compactness u."""
        if self.distances is None:
            self.extract_distances()
            
        # Empirical c^2 from atomic coordinates
        mean_d = np.mean(self.distances)
        var_d = np.var(self.distances)
        empirical_c2 = var_d / (mean_d ** 2)
        
        # Root finding to match empirical c^2 to theoretical GTCM c^2
        # def objective(u):
        #     return self._gtcm_c2(u) - empirical_c2
        def objective(u):
            return self._gtcm_c2(u) - empirical_c2

        print("Empirical c² =", empirical_c2)
        print("f(1.5) =", objective(1.5))
        print("f(6.0) =", objective(6.0))
            
        # Bracket between u=1.5 (hyper-disordered) and u=6.0 (hyper-rigid)
        res = root_scalar(objective, bracket=[1.5, 6.0], method='brentq')
        self.u_val = res.root
        
        # Classification
        if self.u_val < 2.9:
            self.classification = "Intrinsically Disordered (IDP)"
        elif self.u_val < 3.8:
            self.classification = "Globular (Stable Fold)"
        else:
            self.classification = "Miniprotein (Hyper-stable)"
            
        return self.u_val, self.classification

    def _efrf_ode(self, t, s):
        """EFRF Autonomous ODE: ds/dt = F(s)."""
        # Prevent math domain errors during chaotic collapse
        if 4*s + 1 < 0 or s == 0:
            return -1e6 # Drive to negative infinity (collapsed)
            
        z = (2*s + 1 - np.sqrt(4*s + 1)) / (2*s)
        
        if z == 1:
            return -1e6
            
        ds_dt = - (z * (1 + z)) / ((1 - z)**3)
        return ds_dt

    def simulate_unfolding(self, t_max=10.0):
        """Simulate structural decoherence using EFRF."""
        if self.u_val is None:
            self.compute_compactness_u()
            
        # Map topological u to initial kinetic state s0
        # (Simplified heuristic: higher u = higher initial survival state)
        s0 = [self.u_val / 3.0] 
        
        # Event function to detect when s(t) crosses 0 (structural collapse)
        def collapse_event(t, s):
            return s[0] - 0.01 # Threshold for decoherence
        collapse_event.terminal = True
        
        sol = solve_ivp(self._efrf_ode, [0, t_max], s0, 
                        events=collapse_event, max_step=0.01, method='RK45')
                        
        self.t_unfold = sol.t_events[0][0] if sol.t_events[0] else None
        
        return sol.t, sol.y[0], self.t_unfold

# --- Execution Example ---
if __name__ == "__main__":
    # # You must have Biopython installed: pip install biopython
    # # Download a PDB file (e.g., 1AKI for Lysozyme) and place in directory
    # # engine = ProteinEngine8e6("1AKI.pdb") 
    
    # print("GTCM & EFRF Pipeline Initialized.")
    # print("To test on real data, pass a valid .pdb file path to ProteinEngine8e6().")
    
    # # Mock Example (If PDB is loaded)
    # # u, category = engine.compute_compactness_u()
    # # print(f"GTCM Topology (u): {u:.3f} -> {category}")
    # # t_steps, s_traj, t_fail = engine.simulate_unfolding()
    # # print(f"EFRF Decoherence Threshold (t_unfold): {t_fail:.4f} μs")

    if __name__ == "__main__":

        pdb_folder = "pdb_dataset"

        for filename in sorted(os.listdir(pdb_folder)):

            if not filename.endswith(".pdb"):
                continue

            filepath = os.path.join(pdb_folder, filename)

            print("="*70)
            print(filename)

            try:

                # engine = ProteinEngine8e6(filepath)

                # u, category = engine.compute_compactness_u()
                engine = ProteinEngine8e6("pdb_dataset/1AKI.pdb")
                u, category = engine.compute_compactness_u()

                t_steps, s_traj, t_fail = engine.simulate_unfolding()

                print(f"u = {u:.4f}")
                print(f"class = {category}")
                print(f"t_unfold = {t_fail}")

            except Exception as e:
                print("FAILED:", e)