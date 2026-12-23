#!/usr/bin/env python3
"""Verify the tutorial algebra and create its oscillator figures (Python + gnuplot + Ghostscript)."""
import math
import pathlib
import subprocess
from fractions import Fraction as F

ROOT = pathlib.Path(__file__).resolve().parent
FIG = ROOT / 'figures'
FIG.mkdir(exist_ok=True)


def step(q, v, h):
    """Unit-mass, unit-frequency oscillator; return both displacement traces."""
    a, b = -3.0 / h + h / 2.0, 1.0 / h + h / 2.0
    c, d = 6.0 / h + h, 4.0 / h
    r, s = -2.0 * q / h + v, 10.0 * q / h + 4.0 * v
    det = a * d - b * c
    q0, q1 = (r * d - b * s) / det, (a * s - r * c) / det
    v0 = (3.0 * q0 + q1 - 4.0 * q) / h
    v1 = (-3.0 * q0 + q1 + 2.0 * q) / h
    return q0, q1, v0, v1


# Exact fractions independently check the printed one-slab example.
assert F(4)-F(6, 2) == 1
assert F(4, 2)-F(6, 3) == 0
assert F(4, 3)-F(6, 4) == F(-1, 6)

# Verify the Lagrange row transformation as an operator identity on arbitrary data.
trial_q0, trial_q1, trial_v0, trial_v1 = F(2), F(5), F(7), F(11)
trial_qminus, trial_h = F(13), F(17)
delta_q, jump_q = trial_q1-trial_q0, trial_q0-trial_qminus
c0 = delta_q/2-trial_h*(trial_v0/3+trial_v1/6)+jump_q
c1 = delta_q/2-trial_h*(trial_v0/6+trial_v1/3)
assert c0+c1 == trial_q1-trial_qminus-trial_h*(trial_v0+trial_v1)/2
assert 4*c0-2*c1 == 3*trial_q0+trial_q1-4*trial_qminus-trial_h*trial_v0
# For any affine force, the same combination gives its incoming value.
force_in, force_increment = F(3, 7), F(5, 11)
f0, f1 = force_in/2+force_increment/6, force_in/2+force_increment/3
assert 4*f0-2*f1 == force_in
force_out = force_in+force_increment
moment0, moment1 = force_in/3+force_out/6, force_in/6+force_out/3
assert 4*moment0-2*moment1 == force_in
assert -2*moment0+4*moment1 == force_out
assert 4*F(1, 12)-2*F(1, 4) == F(-1, 6)  # Force xi**2.

# Verify momentum row algebra and the conservative cubic-force illustration.
trial_mass, trial_vminus = F(3, 5), F(19)
delta_v, jump_v = trial_v1-trial_v0, trial_v0-trial_vminus
d0 = trial_mass*delta_v/2+trial_h*f0+trial_mass*jump_v
d1 = trial_mass*delta_v/2+trial_h*f1
assert 4*d0-2*d1 == trial_mass*delta_v+4*trial_mass*jump_v+trial_h*(4*f0-2*f1)
assert d0+d1 == trial_mass*(trial_v1-trial_vminus)+trial_h*(f0+f1)
assert 4*F(13, 10)-2*F(49, 20) == F(3, 10)
assert F(1)-F(3, 10) == F(7, 10)


def nonlinear_force_moments(q0, q1):
    """Exact integrals of f(q)=q+q**3 along a linear displacement path."""
    delta = q1-q0
    coefficients = [q0+q0**3, delta+3*q0*q0*delta,
                    3*q0*delta*delta, delta**3]
    average = sum(value/(i+1) for i, value in enumerate(coefficients))
    moment1 = sum(value/(i+2) for i, value in enumerate(coefficients))
    return average, 4*average-6*moment1, coefficients[0]


def nonlinear_residual(q0, q1, qminus, vminus, dt, corrected):
    average, force_star, force_in = nonlinear_force_moments(q0, q1)
    vel0 = (3*q0+q1-4*qminus)/dt
    vel1 = (-3*q0+q1+2*qminus)/dt
    endpoint_force = force_in if corrected else force_star
    return (vel1-vminus+dt*average,
            3*vel0+vel1-4*vminus+dt*endpoint_force)


# Solve conventional and corrected DG independently, checking their different identities.
momentum_energy_defects = []
for corrected in (False, True):
    maximum_defect = 0.0
    for qminus, vminus, dt in ((0.13, 0.7, 0.11), (1.0, 0.0, 0.5), (-0.4, 0.2, 0.3)):
        q0, q1 = qminus, qminus+dt*vminus
        for iteration in range(25):
            r0, r1 = nonlinear_residual(q0, q1, qminus, vminus, dt, corrected)
            if max(abs(r0), abs(r1)) < 1e-13:
                break
            eps = 1e-6
            rp = nonlinear_residual(q0+eps, q1, qminus, vminus, dt, corrected)
            rm = nonlinear_residual(q0-eps, q1, qminus, vminus, dt, corrected)
            a, c = (rp[0]-rm[0])/(2*eps), (rp[1]-rm[1])/(2*eps)
            rp = nonlinear_residual(q0, q1+eps, qminus, vminus, dt, corrected)
            rm = nonlinear_residual(q0, q1-eps, qminus, vminus, dt, corrected)
            b, d = (rp[0]-rm[0])/(2*eps), (rp[1]-rm[1])/(2*eps)
            determinant = a*d-b*c
            q0 -= (d*r0-b*r1)/determinant
            q1 -= (a*r1-c*r0)/determinant
        else:
            raise RuntimeError('Momentum-defect verification solve failed')
        vel0 = (3*q0+q1-4*qminus)/dt
        vel1 = (-3*q0+q1+2*qminus)/dt
        jq, jv = q0-qminus, vel0-vminus
        average, force_star, force_in = nonlinear_force_moments(q0, q1)
        potential0 = q0*q0/2+q0**4/4
        potential1 = q1*q1/2+q1**4/4
        potential_minus = qminus*qminus/2+qminus**4/4
        energy_change = (vel1*vel1-vminus*vminus)/2+potential1-potential_minus
        jump_energy = jv*jv/2+potential_minus-potential0+force_in*jq
        # Check every intermediate equality in the expanded slide derivation.
        kinetic_change = (vel1*vel1-vminus*vminus)/2
        assert abs(kinetic_change + dt*(vel1+vminus)*average/2) < 2e-12
        assert abs(potential1-potential0-average*(q1-q0)) < 2e-12
        from_step3 = dt*jv*average/2-jq*average+potential0-potential_minus
        assert abs(energy_change-from_step3) < 2e-12
        lhs = energy_change+jump_energy
        row4a = dt*jv*average/2+jv*jv/2+jq*(force_in-average)
        row4b = -jv*(vel1-vel0)/2+jq*(force_in-average)
        row4c = jq*(force_in+((vel1-vel0)+4*jv)/dt)
        assert max(abs(lhs-value) for value in (row4a, row4b, row4c)) < 2e-12
        expected_residual = 0.0 if corrected else (force_in-force_star)*jq
        defect = abs(energy_change+jump_energy-expected_residual)
        maximum_defect = max(maximum_defect, defect)
        assert defect < 2e-12
    momentum_energy_defects.append(maximum_defect)

h, qm, vm = F(1, 2), F(1), F(0)
q0, q1, v0, v1 = F(616, 593), F(520, 593), F(-8, 593), F(-284, 593)
assert v0 == (3*q0 + q1 - 4*qm)/h
assert v1 == (-3*q0 + q1 + 2*qm)/h
assert v1-vm + h*(q0+q1)/2 == 0
assert 3*v0+v1-4*vm + h*q0 == 0
assert (q1*q1+v1*v1)/(qm*qm+vm*vm) == F(592, 593)
assert (q1*q1+v1*v1-qm*qm-vm*vm)/2 == -((q0-qm)**2+(v0-vm)**2)/2

# Nonlinear identity: quartic potential, exact integral along a linear path.
energy_defects = []
for loaded in (False, True):
    qminus, vminus, dt = 0.13, 0.7, 0.11
    load0 = 0.3 if loaded else 0.0
    load_average = load0 + 0.2*dt/2 if loaded else 0.0
    q0, q1 = qminus, qminus + dt*vminus
    for iteration in range(20):
        vv0 = (3*q0+q1-4*qminus)/dt
        vv1 = (-3*q0+q1+2*qminus)/dt
        favg = (q0+q1)/2 + (q0**3+q0*q0*q1+q0*q1*q1+q1**3)/4
        force0 = q0+q0**3
        r0, r1 = vv1-vminus+dt*(favg-load_average), 3*vv0+vv1-4*vminus+dt*(force0-load0)
        if max(abs(r0), abs(r1)) < 1e-13:
            break
        a = -3/dt+dt*(0.5+(3*q0*q0+2*q0*q1+q1*q1)/4)
        b = 1/dt+dt*(0.5+(q0*q0+2*q0*q1+3*q1*q1)/4)
        c, d = 6/dt+dt*(1+3*q0*q0), 4/dt
        det = a*d-b*c
        q0 -= (d*r0-b*r1)/det
        q1 -= (a*r1-c*r0)/det
    else:
        raise RuntimeError('Nonlinear example did not converge')
    u0, um, u1 = q0*q0/2+q0**4/4, qminus*qminus/2+qminus**4/4, q1*q1/2+q1**4/4
    energy_defect = (vv1*vv1-vminus*vminus)/2+u1-um+(vv0-vminus)**2/2+force0*(q0-qminus)-(u0-um)
    work = (q1-q0)*load_average + (q0-qminus)*load0
    energy_defect -= work
    assert abs(energy_defect) < 1e-12
    energy_defects.append(energy_defect)

errors = []
for n in (32, 64, 128, 256):
    q, v = 1.0, 0.0
    h = 2*math.pi/n
    for unused in range(n):
        _, q, _, v = step(q, v, h)
    error = math.hypot(q-1, v)
    order = math.log(errors[-1][1]/error, 2) if errors else None
    if order is not None:
        assert 2.9 < order < 3.1
    errors.append((n, error, order))

with (FIG / 'oscillator.csv').open('w') as out:
    out.write('time,exact,dg_h05,dg_h10,energy_h05,energy_h10\n')
    qa, va, qb, vb = 1.0, 0.0, 1.0, 0.0
    for i in range(41):
        t = i*0.5
        # The coarser trajectory is recorded only at its accepted endpoints.
        coarse_q = str(qb) if i % 2 == 0 else 'NaN'
        coarse_e = str(qb*qb+vb*vb) if i % 2 == 0 else 'NaN'
        out.write('{},{},{},{},{},{}\n'.format(t, math.cos(t), qa, coarse_q, qa*qa+va*va, coarse_e))
        _, qa, _, va = step(qa, va, 0.5)
        if i % 2 == 0:
            _, qb, _, vb = step(qb, vb, 1.0)

with (ROOT / 'verification.txt').open('w') as out:
    out.write('Lagrange kinematic row identities and affine/nonlinear force checks: exact PASS\n')
    out.write('Momentum row algebra and cubic-force example: exact PASS\n')
    out.write('Conventional/corrected nonlinear energy identity max defects: {}\n'.format(', '.join('{:.3e}'.format(value) for value in momentum_energy_defects)))
    out.write('Detailed energy derivation: intermediate kinetic/potential and row equalities PASS\n')
    out.write('Incoming-test moments and nonlinear counterexample: exact PASS\n')
    out.write('One-slab rational residuals and quadratic energy identity: exact PASS\n')
    out.write('Quartic-potential energy defects (unloaded, time-varying load): {}\n'.format(', '.join('{:.3e}'.format(value) for value in energy_defects)))
    out.write('Oscillator endpoint error at T=2*pi; ||(q-1,v)||_2\n')
    for n, error, order in errors:
        out.write('N={:3d} error={:.9e} order={}\n'.format(n, error, '-' if order is None else '{:.5f}'.format(order)))

script = r'''
set terminal pdfcairo enhanced color size 7.0,3.5 font "DejaVu Sans,11"
set datafile separator comma
set grid back lc rgb '#dddddd'
set key outside top center horizontal
set samples 1000
set xrange [0:20]
set xlabel 'Time t (unit-frequency oscillator)'
set ylabel 'Accepted displacement'
set output 'figures/oscillator.pdf'
plot cos(x) w l lw 2 lc rgb '#333333' title 'Exact cos(t)', 'figures/oscillator.csv' u 1:3 w lp pt 7 ps 0.35 lw 1.5 lc rgb '#12619a' title 'DG h=0.5', '' u 1:4 w p pt 6 ps 0.7 lc rgb '#bc522c' title 'DG h=1'
set output 'figures/energy.pdf'
set ylabel 'Endpoint energy / initial energy'
set yrange [0.55:1.02]
plot 1 w l dt 2 lc rgb '#333333' title 'Exact', 'figures/oscillator.csv' u 1:5 w lp pt 7 ps 0.3 lw 2 lc rgb '#12619a' title 'DG h=0.5', '' u 1:6 w p pt 6 lc rgb '#bc522c' title 'DG h=1'
set output 'figures/amplification.pdf'
set xlabel 'Resolved frequency x = omega h'
set ylabel 'Amplitude retained per slab'
set xrange [0:10]
set yrange [0:1.05]
plot sqrt((36+4*x*x)/(36+4*x*x+x**4)) w l lw 2 lc rgb '#12619a' title '|r(i omega h)|', 1 w l dt 2 lc rgb '#333333' title 'No numerical damping'
'''
(ROOT / 'figures.gnuplot').write_text(script)
subprocess.run(['gnuplot', 'figures.gnuplot'], cwd=str(ROOT), check=True)
# Normalize Cairo PDFs for compatibility with TeX engines expecting PDF 1.5.
for name in ('oscillator', 'energy', 'amplification'):
    original = FIG / (name + '.pdf')
    converted = FIG / (name + '-compat.pdf')
    subprocess.run(['gs', '-q', '-dBATCH', '-dNOPAUSE', '-sDEVICE=pdfwrite',
                    '-dCompatibilityLevel=1.5', '-sOutputFile=' + str(converted),
                    str(original)], check=True)
    converted.replace(original)
print((ROOT / 'verification.txt').read_text())
