// Soundness sweep for the metric dual-graph test (DualGraphMetricTest in DualGraph.m).
//
// Every quotient X_0^D(N)/W that the pipeline's final data records as hyperelliptic, with D > 1,
// gcd(D, N) = 1, genus >= 3 and D*N <= Bound, must pass the test at every prime p | D: a curve that
// is known to be hyperelliptic and is ruled out would show the test is unsound.
//
//   magma -b Bound:=1500 tools/dualgraph-metric-sweep.m < /dev/null > sweep.log 2>&1
//
// Data:=<file> reads another curve file.  The default is the output of the last pipeline stage.
// Do not use data/all_curves_progress.dat: it predates the correction of the stage that tests
// involutions outside the Atkin-Lehner group, and records as hyperelliptic 29 quotients at
// non-squarefree N that the current pipeline proves not hyperelliptic (23) or leaves undecided (6).
//
// Prints one line per curve ruled out, and a summary of the curves and (curve, prime) pairs checked.

AttachSpec("ShimuraQuotients.spec");
if not assigned Bound then Bound := "1500"; end if;
if not assigned Data then Data := "data/curves_after_UpdateCurves8.dat"; end if;
bound := StringToInteger(Bound);

curves := eval Read(Data);
known := [c : c in curves | c`D gt 1 and GCD(c`D, c`N) eq 1 and c`D * c`N le bound and c`g ge 3
                             and assigned c`IsHyp and c`IsHyp];
printf "%o known-hyperelliptic quotients with D > 1, gcd(D, N) = 1, genus >= 3, DN <= %o\n", #known, bound;

pairs := 0; ruled_out := [];
for i -> c in known do
    for p in PrimeDivisors(c`D) do
        pairs +:= 1;
        if not DualGraphMetricTest(c`D, c`N, c`W, c`g, p) then
            Append(~ruled_out, <c`D, c`N, c`W, c`g, p>);
            printf "RULED OUT (unsound): D = %o, N = %o, W = %o, genus %o, p = %o\n", c`D, c`N, c`W, c`g, p;
        end if;
    end for;
    if i mod 100 eq 0 then printf "  %o of %o curves\n", i, #known; end if;
end for;
printf "%o curves, %o (curve, prime) pairs, %o ruled out\n", #known, pairs, #ruled_out;
quit;
