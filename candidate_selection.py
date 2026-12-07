
import numpy as np


def select_candidates(possible_candidates,
                      min_snr=3.0,
                      snr_fraction=0.35,
                      period_tolerance=0.005,
                      epoch_tolerance=0.05,
                      size_tolerance=0.30):

    # ---------------------------------------
    # STAGE 1: SNR FILTERING
    # ---------------------------------------

    if not possible_candidates:
        return []

    max_snr = max(c['snr'] for c in possible_candidates)

    snr_threshold = max(min_snr, max_snr * snr_fraction)

    filtered = [
        c for c in possible_candidates
        if c['snr'] >= snr_threshold
    ]

    # Highest SNR first
    filtered.sort(key=lambda x: x['snr'], reverse=True)

    print(f"Maximum SNR: {max_snr:.3f}")
    print(f"SNR threshold: {snr_threshold:.3f}")
    print(f"Candidates remaining: {len(filtered)}")

    # ---------------------------------------
    # STAGE 2: DUPLICATE DETECTION
    # ---------------------------------------

    def same_planet(a, b):

        p1 = a['orbit']
        p2 = b['orbit']

        # Compare orbital periods
        period = (p1 + p2) / 2

        period_difference = abs(p1 - p2) / period

        if period_difference > period_tolerance:
            return False

        # Compare reference epochs
        epoch_difference = abs(a['time'] - b['time'])

        # Find distance from nearest integer multiple
        residual = abs(
            (epoch_difference + period / 2) % period
            - period / 2
        )

        if residual > epoch_tolerance:
            return False

        # Compare estimated planet sizes, when available
        if size_tolerance is not None:
            if 'size' in a and 'size' in b:

                s1 = a['size']
                s2 = b['size']

                size_difference = abs(s1 - s2) / max(
                    (abs(s1) + abs(s2)) / 2, 1e-12
                )

                if size_difference > size_tolerance:
                    return False

        return True

    # ---------------------------------------
    # STAGE 3: GROUPING AND CONSOLIDATION
    # ---------------------------------------

    groups = []

    for candidate in filtered:

        matched_group = None

        for group in groups:

            # Require compatibility with every
            # existing detection in the group
            if all(
                same_planet(candidate, member)
                for member in group
            ):
                matched_group = group
                break

        if matched_group is not None:
            matched_group.append(candidate)

        else:
            groups.append([candidate])

    # ---------------------------------------
    # STAGE 4: FINAL RESULTS
    # ---------------------------------------

    best_candidates = []

    for i, group in enumerate(groups):

        # Strongest detection represents the planet
        best = max(group, key=lambda x: x['snr'])

        result = best.copy()

        result['planet'] = i + 1
        result['supporting_detections'] = len(group)
        result['epochs'] = [c['time'] for c in group]
        result['detections'] = group

        best_candidates.append(result)

    return best_candidates
