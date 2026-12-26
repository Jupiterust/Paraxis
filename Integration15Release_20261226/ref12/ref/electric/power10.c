/* Integration10. Offline CORE terminal envelope for one common time interval.
 * No hardware I/O, no state, no permission. Build without fast/finite-only math.
 * Caller ORs POWER (64) or BAND(4) into supervisor history, never auto-clears.
 * Blackout also requires BLACKOUT (128) in supervisor. Supply proof belongs
 * to caller. Zero flags describes an assumed healthy SIL sample only.
 */
#include <stdint.h>
#if defined(__FAST_MATH__) || (defined(__FINITE_MATH_ONLY__) && __FINITE_MATH_ONLY__)
#error "power10 requires ordered comparisons on NaN and infinity"
#endif
#ifdef _WIN32
#define P10_API __declspec(dllexport)
#else
#define P10_API
#endif
enum {
    P10_UV = 1u, P10_OV = 2u, P10_ISOLATED = 4u,
    P10_BAD_SAMPLE = 8u, P10_STALE = 16u, P10_PRIOR_TRIP = 32u,
    P10_BLACKOUT = 64u, P10_RESET_ATTEMPT = 128u
};

/* 0 model band, 1 inhibit new path, 2 latch withdrawal upstream.
 * All asserted bits, including reserved or unknown bits, revoke.
 * Returning 2 does not prove loss of terminal voltage or torque.
 */
P10_API unsigned power10(double lo, double hi, unsigned flags)
{
    if (flags || !(31.0915751 < lo && lo <= hi && hi < 51.6560185))
        return 2u;
    return (lo < 34.0 || hi > 50.4) ? 1u : 0u;
}
