#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""Relative activation changes with a common stimulus-time origin."""
import math


def activation_change_percent(coarse, fine):
    """Use the finer latency as denominator; missing/zero events are unavailable."""
    if len(coarse)!=len(fine):raise ValueError('activation vectors differ in length')
    changes=[]
    for a,b in zip(coarse,fine):
        if a is None or b is None or a<0 or b<=0:changes.append(None);continue
        if not math.isfinite(a) or not math.isfinite(b):raise ValueError('nonfinite activation')
        changes.append(float(100*abs(a-b)/b))
    return changes
