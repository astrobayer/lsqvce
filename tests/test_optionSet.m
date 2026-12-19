function tests = test_optionSet
%TEST_OPTIONSET  lsqvce.optionSet, the front of the options standard, and the Options target.
%   tests = test_optionSet
%
%   The common engine and the entry helper are tested by the carried suites
%   tOptionsEngine and tOptionsConformance; this suite pins what is lsqvce's own:
%   the front's contract, the target "Options" (the schema now holds the defaults
%   of lsqvce.Options, one authority), and fit's pairs over an Options object.
%
%   See also LSQVCE.OPTIONSET, LSQVCE.OPTIONS, LSQVCE.FIT
%
%   Created 2026-12-18 (CET, UTC+01:00) with assistance from Claude (Anthropic), model
%   Claude Opus 5.5 -- the options standard (ci-admin docs/OPTIONS_STANDARD.md).
    tests = functiontests(localfunctions);
end

function testFrontListsTargetsAndRefusesAnUnknownOne(tc)
% categories: contract
    targets = lsqvce.optionSet();
    tc.verifyClass(targets, 'string');
    tc.verifyTrue(any(targets == "Options"));
    tc.verifyError(@() lsqvce.optionSet("noSuchTarget"), 'lsqvce:options:unknownTarget');
    tc.verifyError(@() lsqvce.optionSet("Options", "Estimat", "noise"), ...
        'lsqvce:options:unknownName');
end

function testTheSchemaIsTheOneAuthorityOfTheDefaults(tc)
% categories: contract
    % Oracle: the defaults of lsqvce.Options up to 8.x, written out here once.
    o = lsqvce.optionSet("Options");
    d = lsqvce.Options();
    for f = ["Estimate" "Pool" "ArcFactors" "Robust" "MaxPasses" "Tolerance" "Backend" ...
            "NumProbes" "CacheDays"]
        tc.verifyEqual(d.(f), o.(f), f);
    end
    tc.verifyEqual(o.NoiseEstimation.Grid, 60);
    tc.verifyEqual(o.RobustOpts.MaxPasses, 30);
    tc.verifyEqual(o.Diagnostics.NWorst, 1000);
    tc.verifyEqual(o.Parallel.Mode, "serial");
    tc.verifyEqual(o.GaussNewton.TolF, 1e-10);
    tc.verifyEqual(d.NoiseEstimation, rmfield(o.NoiseEstimation, "meta"));
end

function testOptionsTakesPairsAStructOrBoth(tc)
% categories: contract
    a = lsqvce.Options(Estimate = "noise", NoiseEstimation = struct('Grid', 16));
    b = lsqvce.Options(lsqvce.optionSet("Options", "Estimate", "noise", ...
        "NoiseEstimation.Grid", 16));
    tc.verifyEqual(a.Estimate, "noise");
    tc.verifyEqual(a.NoiseEstimation.Grid, 16);
    tc.verifyEqual(a.NoiseEstimation.Whitener, "toeplitz", 'a partial group keeps the defaults');
    tc.verifyEqual(b.NoiseEstimation, a.NoiseEstimation);
    tc.verifyError(@() lsqvce.Options(estimate = "noise"), 'lsqvce:options:unknownName');
end

function testOverKeepsWhatTheCallDidNotChoose(tc)
% categories: contract
    % WP-131: pairs over an object override only what they name, a partial group
    % field by field.
    base = lsqvce.Options(Estimate = "noise", NoiseEstimation = struct('Whitener', "ar"));
    o = lsqvce.Options.over(base, {'NoiseEstimation', struct('Grid', 16)});
    tc.verifyEqual(o.Estimate, "noise");
    tc.verifyEqual(o.NoiseEstimation.Whitener, "ar");
    tc.verifyEqual(o.NoiseEstimation.Grid, 16);
end
