"""Offline verification of the estimates in PROOF.md."""

import json
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as Rat

import numpy as np
import sympy as sp
from flint import arb, arb_mat, ctx


def identities():
    square, center, point = sp.symbols('square center point', positive=True)
    gap = 1/(square+center)-1/(square+point)
    slack = center**2*(1/center-1/point)/(square+center)**2
    variance = square*(point-center)**2/(point*(square+center)**2*(square+point))
    assert sp.cancel(gap-slack-variance) == 0
    for component, factor in [(slack, 1), (variance, (square-center*point)/(square+point))]:
        remainder = 1/(square+center)-component/((1+center)*component.subs(square, 1))
        assert sp.cancel(remainder-(square-1)*factor/(square+center)**2) == 0
    soft = 1/square-(1/square-1/(square+point))/(1-1/(1+point))
    assert sp.cancel(soft-(square-1)/(square*(square+point))) == 0
    earlier, later, cap = sp.symbols('earlier later cap', positive=True)
    ratio = earlier*(1+later/cap)/(later*(1+earlier/cap))
    residual = (earlier/(square+earlier/cap)-ratio*later/(square+later/cap))/(later*(1-ratio))
    assert sp.cancel(residual+(square-1)*earlier/cap/((square+earlier/cap)*(square+later/cap))) == 0
    print('Symbolic tangent, residuals, soft and crossing identities: OK')


def edge_check():
    size = 7
    left = sp.Matrix([(-1)**index*(index+1) for index in range(size)])
    right = sp.Matrix([3-index for index in range(size)])
    for point in [sp.Rational(1, 100), sp.Integer(1), sp.Integer(100)]:
        def transfer(lag):
            return 1/(lag**2+point)

        kernel = sp.Matrix(size, size, lambda row, col: transfer(row-col)+transfer(row+col+1))
        assert all(kernel[:end, :end].det() > 0 for end in range(1, size+1))
        normal = sp.diag(*[transfer(0)+2*sum(transfer(lag) for lag in range(1, row+1))
                           for row in range(size)])
        direct = left.dot(normal*left)+right.dot(normal*right)-2*left.dot(kernel*right)
        local = sum(vector.dot((normal-kernel)*vector) for vector in (left, right))
        assert direct-local == (left-right).dot(kernel*(left-right)) > 0
    print('Exact signed two-band folding and positive minors: OK')

ctx.dps = 100
weights = [10000, 4270, 3878, 2599, 1798, 1232, 856, 603, 433, 316,
           235, 178, 137, 107, 85, 69, 56, 47, 40, 34, 30, 26, 23, 21]
tail = 20


def weight(index):
    index = max(index, -1-index)
    return weights[index] if index < len(weights) else tail


def envelope(lag):
    square = lag**2
    return (square-1)*max(Rat(1, square**2), Rat(2, (square+2)**2))


def schur():
    cutoff = 256
    worst = Rat(0)
    for row in range(64):
        total = Rat(4*tail, cutoff)
        for lag in range(1, cutoff+1):
            total += envelope(lag)*(weight(row-lag)+weight(row+lag)
                                    + 2*(lag <= row)*weight(row))
        ratio = total / ((2*row+1)*weight(row))
        worst = max(worst, ratio)
        assert 3*ratio < 1, (row, float(ratio))
    far = (8 + Rat(4*sum(weights), tail*(64-len(weights)+1)**2))/129
    assert 3*far < 1
    assert max(worst, far) < Rat(325302, 10**6)
    print('Schur upper (display rounded):', float(max(worst, far)))
    trial = 1 + Rat(3, 4) + (Rat(3, 11)-2)/16 - Rat(28, 100)*Rat(25, 16)
    assert trial-Rat(19, 16) == Rat(3, 176)
    print('Trial margin:', trial-Rat(19, 16))
    extra = Rat(2, 25)
    gain = 2*extra*(Rat(1, 2)+Rat(3, 11)+(1+Rat(1, 6))/4)
    gain += extra**2*(Rat(1, 9)-3-5)
    margin = trial-Rat(19, 16)+gain+Rat(28, 100)*Rat(25, 16)-Rat(3, 10)*(Rat(5, 4)+extra)**2
    assert margin == Rat(432527, 9900000)
    print('Three-coordinate margin:', margin)
    return {'two': str(trial-Rat(19, 16)), 'three': str(margin),
            'schur_upper': str(max(worst, far))}


def ball(value):
    return arb(value.numerator)/value.denominator


def critical_example():
    def stable(scale):
        ratio = 2*scale/3
        first, second, third = [scale/(lag**2+ratio) for lag in (1, 2, 3)]
        penalty = Rat(1, 5)
        top = 1-first+penalty
        bottom = 3+2*first-third+penalty
        return top > 0 and top*bottom > (first+second-penalty)**2

    lower, upper = Rat(0), Rat(3)
    assert stable(lower) and not stable(upper)
    for step in range(260):
        middle = (lower+upper)/2
        if stable(middle):
            lower = middle
        else:
            upper = middle
    interval = 1/(2*arb.pi()*ball(lower).union(ball(upper)).sqrt())
    assert interval.rad() < arb('1e-70')
    center = '0.1025945713572794145655260715293629894901677337271400277435913666528350'
    radius = '4.83e-73'
    assert abs(interval-arb(center)) < arb(radius)
    print('Two-mode sharp Tc/sqrt(A):', center, '+/-', radius)
    return {'center': center, 'radius': radius, 'bisections': 260}


def infinite_example(inverse_cap, lower, upper):
    size = 128
    assert 17*4*3 < 2*size+1

    def stable(scale, include_tail):
        transfers = [arb(0)] + [scale/(lag**2+scale*ball(inverse_cap)) for lag in range(1, 2*size)]
        diagonal = arb(0)
        factors = []
        for row in range(size):
            diagonal += 2*transfers[row]
            entries = [arb(row < 2)/5-transfers[row-col]-transfers[row+col+1]
                       for col in range(row+1)]
            entries[row] += 2*row+1+diagonal
            if include_tail:
                entries[row] -= scale/16*(tail_sum(size-row)+tail_sum(size+row+1))
            for col in range(row):
                previous = factors[col]
                entries[col] /= previous[col]
                for index in range(col+1, row):
                    entries[index] -= entries[col]*factors[index][col]
                entries[row] -= entries[col]**2
            if entries[row] < 0:
                return False
            assert entries[row] > 0
            entries[row] = entries[row].sqrt()
            factors.append(entries)
        return True

    @lru_cache(None)
    def tail_sum(start):
        return arb(1)/start**2 + arb(1)/start

    lower, upper = ball(lower), ball(upper)
    assert 0 < lower and lower < upper and upper < 3
    assert stable(lower, True) and not stable(upper, False)
    interval = 1/(2*arb.pi()*lower.union(upper).sqrt())
    print('Infinite sharp Tc/sqrt(A), inverse cap', inverse_cap, interval.str(12))


def adversarial():
    count = 0
    for center in (Rat(1, 10**30), Rat(1), Rat(2)):
        for offset in (Rat(1, 10**25), Rat(1, 2), 1-Rat(1, 10**28)):
            for factor in (1+Rat(1, 10**25), Rat(2), Rat(10**30)):
                low, high = center*(1-offset), center*factor
                mass = (1/center-1/high)/(1/low-1/high)
                for fraction in (Rat(0), Rat(1, 2), Rat(1)):
                    spectrum = [(low, fraction*mass), (high, 1-fraction*mass)]

                    def gap(square):
                        return 1/(square+center)-sum(prob/(square+point)
                                                     for point, prob in spectrum)

                    deficit = (1+center)*gap(1)
                    assert 0 < deficit < 1
                    for lag in (1, 2, 3, 7, 64, 10**6):
                        square = lag**2
                        residual = 1/(square+center)-gap(square)/deficit
                        assert abs(residual) <= envelope(lag)
                        count += 1
    print('Exact adversarial scalar checks:', count)
    assert count == 486
    return count


def scalar():
    square, center, point = sp.symbols('square center point', positive=True)
    upper = (square-1)/(square+center)**2
    lower = -center*upper
    second = upper*(square-center*point)/(square+point)
    assert sp.cancel(1/(square+center)-(1+center)/(square+center)**2-upper) == 0
    assert sp.cancel(second-lower-upper*square*(1+center)/(square+point)) == 0
    assert sp.cancel(upper-second-upper*point*(1+center)/(square+point)) == 0
    variance = square*(point-center)**2/(point*(square+center)**2*(square+point))
    assert sp.limit(variance, point, sp.oo) == square/(square+center)**2
    soft = (square-1)/(square*(square+point))
    assert sp.cancel((1+point)/(square+point)-1/square-point*soft) == 0
    assert sp.limit(soft, point, sp.oo) == 0
    count = 0
    for lag in [*range(1, 257), 10**6]:
        square = lag**2
        envelope = (square-1)*max(Rat(1, square**2), Rat(2, (square+2)**2))
        for center in [Rat(1, 10**24), *(Rat(index, 32) for index in range(1, 65))]:
            upper = (square-1)/(square+center)**2
            assert max(upper, center*upper) <= envelope
            count += 1
        for point in (Rat(1, 10**15), Rat(2), Rat(10**15)):
            deficit = (1+point/(1+point))/2
            residual = point*(square-1)/(2*deficit*(1+point)*square*(square+point))
            assert 0 <= residual <= envelope
            assert (1-deficit)/square+deficit*residual == 1/(2*(square+point))
    print('Exact endpoint pairs:', count, '; soft mixtures with half unused budget: OK')
    lags = np.arange(1, 10001, dtype=float)
    for scale in (0.1, 1, 3, 10):
        for epsilon in (1, .1, .01, .001):
            error = np.sum(scale/lags**2-scale/(lags**2+scale*epsilon**2))
            assert 0 < error < 1.083*scale**2*epsilon**2
    assert count == 16705
    return count


def folded_schur():
    weights = [10000, 4270, 3878, 2599, 1798, 1232, 856, 603, 433, 316, 235, 178,
               137, 107, 85, 69, 56, 47, 40, 34, 30, 26, 23, 21] + [20]*488
    envelope = [Rat(0)] + [max(Rat(index**2-1, index**4),
                               Rat(2*(index**2-1), (index**2+2)**2))
                           for index in range(1, 608)]
    ratios = []
    for row in range(96):
        total = sum(weight*(envelope[abs(row-col)]+envelope[row+col+1])
                    for col, weight in enumerate(weights))
        total += 2*weights[row]*sum(envelope[:row+1])
        total += Rat(40, 511-row)+Rat(40, 512+row)
        ratios.append(total/((2*row+1)*weights[row]))
    far = (8+Rat(4*sum(weights[:24]), 20*73**2))/193
    assert max(*ratios, far) < Rat(325302, 10**6)
    print('Independent folded Schur bound:', float(max(*ratios, far)))
    return str(max(*ratios, far))


def fourier():
    angle, root = sp.symbols('angle root', positive=True)
    lag = sp.symbols('lag', integer=True, nonnegative=True)
    integral = sum(sp.exp(-sign*root*sp.pi)*sp.integrate(
        sp.exp(sign*root*angle)*sp.cos(lag*angle), (angle, 0, sp.pi), conds='none')
        for sign in (-1, 1))/2
    coefficient = integral/(root*sp.sinh(sp.pi*root))
    assert sp.simplify(coefficient.rewrite(sp.exp)-1/(lag**2+root**2)) == 0
    print('SymPy Fourier coefficients including zero: OK')


def bands():
    rng = np.random.default_rng(189402)
    worst = 0
    for count in (3, 4):
        for trial in range(200):
            size = int(rng.integers(3, 17))
            modes = np.arange(size)
            full = np.arange(-size, size)
            distance = abs(full[:, None]-full)
            weights = rng.uniform(.2, 2, count)
            masses = rng.uniform(.01, 1, (count, count, 3))
            masses += masses.transpose(1, 0, 2).copy()
            if trial % 5 == 0:
                masses[0, 1:] = masses[1:, 0] = 0
            points = 10**rng.uniform(-2, 2, 3)
            transfers = (masses/weights[:, None, None]) @ (1/(points[:, None]+np.arange(2*size)**2))
            gaps = rng.normal(size=(count, size))
            if trial % 2:
                gaps = gaps+1j*rng.normal(size=gaps.shape)
            if trial % 7 == 0:
                gaps[:] = gaps[0]
            mask = rng.random(size)
            bare = np.diag(2*modes+1)+2*rng.random()*np.outer(mask, mask)
            direct = reduced = static = edge = 0.
            for left, vector in enumerate(gaps):
                weight = weights[left]
                direct += weight*np.vdot(vector, bare@vector).real
                row = transfers[left].sum(axis=0)
                row[0] = 0
                scalar_form = bare+np.diag(2*np.cumsum(row[:size]))
                scalar_form -= row[abs(modes[:, None]-modes)]+row[modes[:, None]+modes+1]
                reduced += weight*np.vdot(vector, scalar_form@vector).real
                for right, other in enumerate(gaps):
                    values = transfers[left, right]
                    extended = np.r_[vector[::-1], vector]
                    partner = np.r_[other[::-1], other]
                    pairing = np.vdot(extended, values[distance]@partner)/2
                    normal = values[0]+2*np.r_[0., np.cumsum(values[1:size])]
                    direct += weight*(normal@abs(vector)**2-pairing.real)
                    kernel = values[abs(modes[:, None]-modes)]+values[modes[:, None]+modes+1]
                    assert np.isclose(pairing, np.vdot(vector, kernel@other), atol=1e-10)
                    if values[0]:
                        assert np.linalg.eigvalsh(kernel)[0] > 0
                    delta = vector-other
                    edge += weight*np.vdot(delta, kernel@delta).real/2
                    static += weight*values[0]*np.vdot(delta, delta).real/2
            assert (static == 0) == (trial % 7 == 0)
            assert (edge == 0) == (trial % 7 == 0)
            error = abs(direct-reduced-edge)/(1+abs(reduced)+edge)
            worst = max(worst, error)
            assert error < 1e-14
    print('400 reciprocal systems, worst scaled square-identity error:', worst)


def head(scale, capped, charged):
    size = 128
    shift = 2*scale/3 if capped else 0
    values = [arb(0)]+[scale/(lag**2+shift) for lag in range(1, 2*size)]
    matrix = arb_mat(size, size)
    for row in range(size):
        for col in range(size):
            matrix[row, col] = -values[abs(row-col)]-values[row+col+1]
            if row < 2 and col < 2:
                matrix[row, col] += arb(1)/5
        matrix[row, row] += 2*row+1+2*sum(values[1:row+1])
        if charged:
            matrix[row, row] -= scale/16*sum(arb(start+1)/start**2
                                             for start in (size-row, size+row+1))
    return matrix


def brackets():
    ctx.prec = 192
    assert 257 > 17*4*3
    results = {}
    for capped, low, high, center, radius in [(True, '1.96', '1.9673', '.114', '.000530'),
                                               (False, '.949', '.94971', '.1633', '.0000756')]:
        lower, upper = arb(low), arb(high)
        assert 0 < lower and lower < upper and upper < 3
        charged = head(lower, capped, True)
        eigenvalues, basis = np.linalg.eigh(np.array(charged.tolist(), dtype=float))
        transform = arb_mat((basis/np.sqrt(eigenvalues)).tolist())
        result = transform.transpose()*charged*transform
        errors = [sum(abs(result[row, col]-int(row == col)) for col in range(128))
                  for row in range(128)]
        assert all(error < arb('1e-8') for error in errors)
        plain = head(upper, capped, False)
        direction = np.linalg.eigh(np.array(plain.tolist(), dtype=float))[1][:, :1]
        witness = arb_mat(direction.tolist())
        energy = (witness.transpose()*plain*witness)[0, 0]
        assert energy < 0
        minimum, maximum = [1/(2*arb.pi()*scale.sqrt()) for scale in (upper, lower)]
        assert minimum > arb(center)-arb(radius) and maximum < arb(center)+arb(radius)
        bounds = (['0.11347098', '0.11368211'] if capped else
                  ['0.16331445', '0.16337554'])
        assert arb(center)-arb(radius) < arb(bounds[0]) < minimum
        assert maximum < arb(bounds[1]) < arb(center)+arb(radius)
        results['capped' if capped else 'uncapped'] = {
            'q_open': [low, high], 'ratio_closed': bounds,
            'center': center, 'radius': radius, 'congruence_row_error': '< 1e-8',
            'witness_energy': '< 0'}
        print('capped:', capped, 'max congruence error < 1e-8, witness:', energy.str(12),
              'ratio endpoints:', minimum.str(16), maximum.str(16))
    return results


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    identities()
    fourier()
    edge_check()
    exact = schur()
    exact['column_upper'] = folded_schur()
    exact['endpoint_pairs'] = scalar()
    exact['mixture_checks'] = adversarial()
    two_mode = critical_example()
    infinite_example(Rat(2, 3), Rat('1.96'), Rat('1.9673'))
    infinite_example(Rat(0), Rat('.949'), Rat('.94971'))
    infinite = brackets()
    bands()
    report = {'exact': exact, 'two_mode': two_mode, 'infinite': infinite,
              'parameters': {'mask_indices': [0, 1], 'mu_star': '1/10',
                             'finite_cap': '3/2', 'head_size': 128},
              'bands': {'seed': 189402, 'systems': 400, 'max_scaled_error': '< 1e-14'}}
    target = Path(__file__).resolve().parent / 'results' / 'certificate.json'
    target.parent.mkdir(exist_ok=True)
    target.write_text(json.dumps(report, sort_keys=True, indent=2)+'\n', encoding='utf-8')
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()


