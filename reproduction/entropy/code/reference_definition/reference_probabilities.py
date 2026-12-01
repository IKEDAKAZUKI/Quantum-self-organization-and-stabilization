"""Positive reference probabilities for conditional full-lattice bounds.

The reference is an auxiliary law. None of these functions change the
physical Gillespie generator. All entropies use natural logarithms.
"""
from functools import lru_cache
import numpy as np
from scipy.linalg import expm
from scipy.stats import poisson


@lru_cache(maxsize=512)
def occupation_reference(alpha, base, duration, radius=80):
    """Killed birth-death probabilities, with explicit missing-mass bounds.

    Rates at displacement d are base + alpha*max(-d,0) upwards and
    base + alpha*max(d,0) downwards. Positive uniformization uses separately
    evaluated Poisson weights, so an underflow of the k=0 weight does not
    remove the entire distribution when the uniformization mean is large.
    """
    alpha, base, duration = map(float, (alpha, base, duration))
    if min(alpha, base, duration) < 0 or base == 0 or radius < 1:
        raise ValueError('Invalid reference parameters')
    d = np.arange(-radius, radius + 1, dtype=float)
    up = base + alpha * np.maximum(-d, 0)
    down = base + alpha * np.maximum(d, 0)
    rate = float(np.max(up + down))
    mean = rate * duration
    last = int(np.ceil(mean + 14 * np.sqrt(mean + 1) + 120))
    weights = poisson.pmf(np.arange(last + 1), mean)
    step = np.zeros(2 * radius + 1)
    step[radius] = 1.
    body = weights[0] * step
    stay = 1 - (up + down) / rate
    for k in range(1, last + 1):
        nxt = stay * step
        nxt[1:] += up[:-1] * step[:-1] / rate
        nxt[:-1] += down[1:] * step[1:] / rate
        step = nxt
        body += weights[k] * step
    # To leave [-R,R], at least R+1 outward moves are required. Their total
    # rate is at most 2*base. This bounds escape for the untruncated chain.
    escape = float(poisson.sf(radius, 2 * base * duration))
    series_tail = float(poisson.sf(last, mean))
    return body, escape, series_tail


@lru_cache(maxsize=128)
def phase_transition(duration, conversion_rate):
    """Columns correspond to [unconverted +,-,0; converted retained,0]."""
    g = np.zeros((5, 5))
    for a, b, rate in [(0,1,1.),(1,0,21.),(0,2,.0002),(1,2,.0002),
                       (2,0,1.),(2,1,1.),(0,3,conversion_rate),
                       (1,3,conversion_rate),(2,4,conversion_rate),
                       (3,4,.0002),(4,3,2.)]:
        g[b,a] += rate
        g[a,a] -= rate
    return expm(float(duration) * g)


def exact_label_entropy(time):
    prob = phase_transition(float(time), 0.) @ np.array([.5,.5,0.,0.,0.])
    positive = prob > 0
    return float(-np.dot(prob[positive], np.log(prob[positive])))


def phase_cross_entropies(initial_state, final_state, duration, conversion_rate,
                         unconditional_initial=False):
    """Whole-lattice per-cell cross entropies of the physical label laws.

    A converted retained site represents an equal mixture of two physical
    phase signs, which is restored exactly in both marginal and joint scores.
    """
    _, initial_s, initial_h = initial_state
    _, s, h = final_state
    initial = np.where(initial_h == 1, np.where(initial_s == 0, 4, 3),
                       np.where(initial_s == 0, 2, np.where(initial_s > 0, 0, 1)))
    transition = phase_transition(float(duration), float(conversion_rate))
    if unconditional_initial:
        p0 = transition @ np.array([.5,.5,0.,0.,0.])
        p = np.repeat(p0[:, None], len(s), axis=1)
    else:
        p = transition[:, initial]
    ps = np.array([p[0]+p[3]/2, p[1]+p[3]/2, p[2]+p[4]])
    pe = np.array([p[:3].sum(0), p[3:].sum(0)])
    pl = np.array([ps[:2].sum(0), ps[2]])
    logs = np.log(np.maximum(ps, 1e-300))
    logse = np.log(np.maximum(p, 1e-300))
    loge = np.log(np.maximum(pe, 1e-300))
    logl = np.log(np.maximum(pl, 1e-300))
    cs = np.where(s == 0, -logs[2],
                  np.where(h == 1, -.5*(logs[0]+logs[1]),
                           np.where(s > 0, -logs[0], -logs[1]))).mean()
    cse = np.where(h == 0,
                   np.where(s == 0, -logse[2], np.where(s > 0, -logse[0], -logse[1])),
                   np.where(s == 0, -logse[4], -logse[3]+np.log(2))).mean()
    cl = np.where(s == 0, -logl[1], -logl[0]).mean()
    ce = np.where(h == 0, -loge[0], -loge[1]).mean()
    return dict(S=float(cs), SE=float(cse), leakage=float(cl), E=float(ce))


def occupation_cross_entropy(initial_state, final_state, alpha, base, duration, radius=80):
    displacement = final_state[0].astype(int) - initial_state[0].astype(int)
    body, escape, series_tail = occupation_reference(alpha, base, duration, radius)
    # Adding upper bounds for both discarded contributions makes -log(qbar)
    # a lower bound to the exact reference cross entropy before path KL.
    omitted = escape + series_tail
    pbar = np.where(np.abs(displacement) <= radius,
                    body[np.clip(displacement + radius, 0, 2*radius)] + omitted,
                    omitted)
    if np.any(pbar <= 0):
        raise ArithmeticError('Unresolved reference probability')
    return float(-np.log(pbar).mean())
