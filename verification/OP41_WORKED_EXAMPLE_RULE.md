# OP-41 rule: worked example on the DNS channel record (written 2026-12-29, before any OP-41 computation)
Purpose: an illustration for the revised rare-events paper, not a test of a hypothesis. No pass/fail claim. All outcomes below are reported whatever they are.
Already seen before writing this: OP-10 results (I = 0.419, median duration of X>3 is 2.6 t+), OP-24 tail-test results for this record.

Data: ts_channel, streamwise component, 500 stations, 4000 steps, dt+ = 0.0065*0.0499*998. X = stress / pooled mean.
Response: e^{Theta X}, Theta = 1, 2, 3. Main case Theta = 2 (the value used in the paper's synthetic tests).
Threshold u: pooled 99% quantile (main), 95% (secondary).
1. Report p, u, m, Theta*m, body B, exponential-tail T = p e^{Theta u}/(1-Theta m), tail share T/(B+T), and the direct average.
   95% interval for Theta*m: bootstrap over the 50 (wall, x) groups of 10 stations, 2000 resamples, u re-selected, seed 41.
2. Event = run of exceedances at one station; exceedances closer than r+ are one event. r+ = 20 (main), 10 and 50 (sensitivity).
   Report events per station and event rate per viscous time. An event count is a proxy for independent excesses, not a validated effective size.
3. Events needed: smallest k with a 90% chance that the optimal 95% limit lies below 2R (Prop. 1 with c_T = 2 + B/T), at the point value of Theta*m and at both interval ends. "None" if Theta*m >= 1.
   Record length for ONE station = k / event rate, in viscous times and in units of h/u_tau (Re_tau = 998). Also the number of stations of this length.
4. Direct check, no tail model: for each station, average e^{Theta X} over its own record; report the share of the 500 stations below half and above twice the pooled average, and the 5-95% range of the ratio. Same for the mean of X.
Figure: the stress at one station against time, with events marked, and the station-to-station spread. Station shown = the one whose peak X is the median of the 500 station peaks (so not picked for drama).
