"""Q3 sensitivity: dwarf and MW with the uncapped Moster M200 (cap removed)."""
import common, q3_adiabatic as Q
orig = common.m200_from_mstar
Q.m200_from_mstar = lambda ms: orig(ms, cap=False)
out = []
Q.solve(1e9, 1.2, 1e9, 'Dwarf M*=1e9 Mb=1e9 Rd=1.2, Moster UNCAPPED', (0.3, 10.0), out)
Q.solve(3e9, 1.2, 1e9, 'Dwarf M*=1e9 Mb=3e9 Rd=1.2, Moster UNCAPPED', (0.3, 10.0), out)
print('\n'.join(out)); open('q3_uncapped_out.txt', 'w').write('\n'.join(out) + '\n')
