"""Q2 supplement: coupling tied to contrast, c = A (so that c(0)=0: Newton in the unpolarised vacuum).
g(A) = G_A(b + (1-A) q) - (b + (1-A) q)/2 + n/2.  Is the rule g = b + max(p*, q/2) reachable?"""
import numpy as np, importlib.util
spec = importlib.util.spec_from_file_location("m", "/home/claude/gkr/dossier_1194/V/q123_algebra.py")
import io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
    m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
out = []
for b in [0.01, 0.1, 1.0]:
    p = m.pstar(b)
    for qf in [0.5, 1.5, 3.0, 6.0]:
        q = qf * p
        As = np.linspace(0, 1, 201)
        gs = np.array([m.g_closed(A, b, q, A) for A in As])
        target = b + max(p, q / 2)
        reach = np.any(np.isclose(gs, target, rtol=1e-3)) or (gs.min() <= target <= gs.max())
        out.append(f"b={b:5.2f} q/p*={qf:3.1f}: g(A=0)={gs[0]:.4f} (=n) min_A g={gs.min():.4f} at A={As[gs.argmin()]:.2f}, "
                   f"g(A=1)={gs[-1]:.4f}; rule target={target:.4f}; reachable: {reach}")
txt = "\n".join(out); print(txt)
open("/home/claude/gkr/dossier_1194/V/q2_cA_out.txt", "w").write(txt + "\n")
