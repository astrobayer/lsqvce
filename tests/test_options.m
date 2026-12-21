function tests = test_options
%TEST_OPTIONS  lsqvce.Options v5: 13 knobs + 5 groups, typed, one mechanism.
%   tests = test_options
%
%   R5 M5 (WP-87, decision R5-D2): the option space was cut from 62 flat knobs
%   to 13 top-level properties and five typed groups; Name=Value on
%   lsqvce.fit is the same mechanism as the object. Pinned here: the count
%   (deliberately), typed refusals with MATLAB ids at assignment, the group
%   merge (a partial struct onto the defaults; unknown fields refused with
%   the lsqvce id), value semantics, the engine argument lists, and the
%   display.
%
%   See also LSQVCE.OPTIONS, LSQVCE.FIT, TEST_FIT
%
%   Updated 2026-12-04 (CET, UTC+01:00), WP-192 (readability review, interface D-001, A-018, A-009, A-010; 8.0.0).
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
%   Created 2026-09-03 (CEST, UTC+02:00) with assistance from Claude
%   (Anthropic), model Claude Fable 5.1 -- R5 Level M5, WP-87.
    tests = functiontests(localfunctions);
end

function testFitPairsOverrideOptsFieldByField(tc)
% categories: contract
    % WP-131: fit's help says the Name=Value pairs override OPTS. A partial
    % group struct went through the group setter, which merges onto the
    % DEFAULTS: fit(data, Options(NoiseEstimation=struct('Whitener',"ar")),
    % NoiseEstimation=struct('Grid',16)) ran with the default whitener. fit now merges
    % the pair onto opts' group first; the Options object itself keeps its
    % documented semantics (a partial struct onto the defaults).
    rs = RandStream('mt19937ar', 'Seed', 131);
    A = randn(rs, 30, 3);  l = A*[1; 2; 3] + 0.1*randn(rs, 30, 1);
    o = lsqvce.Options(NoiseEstimation=struct('Whitener', "ar"), Verbose=false);
    R = lsqvce.engine.fitDeclaration(struct('A', A, 'l', l), o, NoiseEstimation=struct('Grid', 16));
    tc.verifyEqual(string(R.meta.options.NoiseEstimation.Whitener), "ar", 'the field opts set survives');
    tc.verifyEqual(R.meta.options.NoiseEstimation.Grid, 16, 'the field the pair set wins');
    o2 = lsqvce.Options(NoiseEstimation=struct('Whitener', "ar"));
    o2.NoiseEstimation = struct('Grid', 16);
    tc.verifyEqual(string(o2.NoiseEstimation.Whitener), "toeplitz", 'the object keeps merging onto the defaults');
end

function testKnobCountIsDeliberate(tc)
% categories: contract
    s = lsqvce.Options().toStruct();
    tc.verifyEqual(numel(fieldnames(s)), 19, ...
        ['14 knobs + 5 groups -- update on purpose. FileID and ShowOnScreen went in ' ...
         'WP-209 (10.1.0, ci-admin R8: where the run''s messages go). Reg/RegLambda/RegMatrix went ' ...
         'in R5-D8 round 5 (regularisation is DECLARED); MinPasses and LogFile ' ...
         'went in R6 WP-101, where they were found to have no consumer anywhere ' ...
         'in the package -- help line, property, disp table, and nothing else']);
    tc.verifyEqual(sort(fieldnames(s)).', sort({'Estimate','Pool','ArcFactors','Robust', ...
        'MaxPasses','Tolerance','Backend','NumProbes','TraceSeed','CacheDays','Verbose', ...
        'FileID','ShowOnScreen','OnPass', ...
        'NoiseEstimation','RobustOpts','Diagnostics','Parallel','GaussNewton'}));
end

function testGaussNewtonNoiseFloorIsOffAndForwarded(tc)
% categories: contract
    % WP-166: NoiseFloor is off unless asked (no existing fit changes), its
    % default has one authority, and engineArgs forwards it to adjustNonlinear.
    o = lsqvce.Options();
    tc.verifyEqual(o.GaussNewton, lsqvce.Options.gaussNewtonDefaults());
    tc.verifyFalse(o.GaussNewton.NoiseFloor);
    a = o.engineArgs('adjustNonlinear');
    k = find(strcmp(a.nv(1:2:end), 'NoiseFloor'));
    tc.verifyNumElements(k, 1);
    tc.verifyEqual(a.nv{2*k}, false);
    o.GaussNewton = struct('NoiseFloor', true);
    a = o.engineArgs('adjustNonlinear');
    tc.verifyEqual(a.nv{2*find(strcmp(a.nv(1:2:end), 'NoiseFloor'))}, true);
    tc.verifyEqual(o.GaussNewton.TolF, 1e-10, 'the other fields keep their defaults');
end

function testTypedRefusalsAtAssignment(tc)
% categories: contract, robustness
    tc.verifyError(@() lsqvce.Options(Estimate="vce"),   'lsqvce:options:notAllowed');
    tc.verifyError(@() lsqvce.Options(Robust="irls"),    'lsqvce:options:notAllowed');
    tc.verifyError(@() lsqvce.Options(MaxPasses=2.5),    'lsqvce:options:badRange');
    tc.verifyError(@() lsqvce.Options(Tolerance=0),      'lsqvce:options:badRange');
    tc.verifyError(@() lsqvce.Options(Backend="lu"),     'lsqvce:options:notAllowed');
    tc.verifyError(@() lsqvce.Options(Verbose=7),        'lsqvce:Options:badVerbose');
    tc.verifyError(@() lsqvce.Options(NoiseEstimation=struct('Grid', "lots")), 'lsqvce:options:badType');
end

function testConstructorMatchesNamesLikeFit(tc)
% categories: contract, robustness
    % WP-191 (readability review D-011): the constructor had no arguments block --
    % its name lookup was case-sensitive, unlike fit(..., Name=Value), and an odd
    % argument count died on an index error. It now declares nv.?lsqvce.Options,
    % the block fit uses.
    % 10.0.0 (WP-205): names are exact, as in every astrobayer toolbox; a name in
    % another case is refused with the exact name as the hint (D-011's any-case match ends)
    tc.verifyError(@() lsqvce.Options(estimate="noise"), 'lsqvce:options:unknownName');
    try
        lsqvce.Options(estimate="noise");
    catch ex
        tc.verifySubstring(ex.message, 'Estimate', 'the hint names the exact name');
    end
    o = lsqvce.Options(Estimate="noise", MaxPasses=3, NoiseEstimation=struct('Grid', 16));
    tc.verifyEqual(o.Estimate, "noise");
    tc.verifyEqual(o.MaxPasses, 3);
    tc.verifyEqual(o.NoiseEstimation.Grid, 16, 'the group setter still merges onto the defaults');
    tc.verifyEqual(o.NoiseEstimation.Whitener, "toeplitz");
    threw = false;  id = '';
    try
        lsqvce.Options('Estimate', "noise", 'MaxPasses');
    catch ex
        threw = true;  id = ex.identifier;
    end
    tc.verifyTrue(threw, 'an odd argument count is refused');
    tc.verifyFalse(any(strcmp(id, {'MATLAB:badsubscript', 'MATLAB:index:outOfBounds'})), ...
        sprintf('refused by the argument validation, not an index error (got %s)', id));
end

function testWhitenerIsValidatedInAnyCase(tc)
% categories: contract, robustness
    % WP-135 (review 3, lane 4): NoiseEstimation.Whitener was forwarded raw -- "AR"
    % worked under Estimate "none" and died mid-run under "noise"
    % (jointModelOpt's mustBeMember), "foo" ran until an engine refused it.
    tc.verifyError(@() lsqvce.Options(NoiseEstimation=struct('Whitener', "foo")), 'lsqvce:Options:badWhitener');
    tc.verifyError(@() lsqvce.Options(NoiseEstimation=struct('Whitener', 3)), 'lsqvce:options:badType');
    o = lsqvce.Options(NoiseEstimation=struct('Whitener', "AR"));
    a = o.engineArgs('adjustBlock');
    tc.verifyEqual(a.nv{find(strcmp(a.nv(1:2:end), 'PsdMode')) * 2}, "ar");
end

function testGroupMergeOntoDefaults(tc)
% categories: contract
    o = lsqvce.Options(NoiseEstimation=struct('Grid', 2160));
    tc.verifyEqual(o.NoiseEstimation.Grid, 2160);
    tc.verifyEqual(o.NoiseEstimation.Whitener, "toeplitz", 'untouched fields keep their defaults');
    tc.verifyEqual(o.NoiseEstimation.SkipThreshold, 0.2);
    o.Parallel.Mode = "parfor";                       % field assignment
    tc.verifyEqual(o.Parallel.Mode, "parfor");
    tc.verifyEqual(o.Parallel.Threshold, 8);
    tc.verifyError(@() lsqvce.Options(NoiseEstimation=struct('Lags', 5)), 'lsqvce:options:unknownName');
    % WP-118 part 2 (user decision 2026-10-10): NoiseEstimation.MeanType is retired -- the
    % arc factors are absolute since 6.1.6, gamma-bar no longer scales them
    tc.verifyError(@() lsqvce.Options(NoiseEstimation=struct('MeanType', "plain")), 'lsqvce:options:unknownName', ...
        'the retired MeanType is refused by name, not silently ignored');
    tc.verifyFalse(isfield(lsqvce.Options().NoiseEstimation, 'MeanType'));
    % 10.0.0: through the constructor an unknown group field is the engine's
    % unknownName; assigned to an existing object the class's setter still refuses it
    o = lsqvce.Options();
    tc.verifyError(@() setGroup(o, 'NoiseEstimation', struct('Lags', 5)), 'lsqvce:Options:badGroupField');
    tc.verifyError(@() lsqvce.Options(NoiseEstimation=struct('Grid', 1.5)), 'lsqvce:Options:badGrid', ...
        'a number of the right class but no integer >= 2 is the class''s own refusal');
    tc.verifyError(@() lsqvce.Options(Diagnostics=42), 'lsqvce:options:badType', 'a non-struct is refused by the type');
end

function testValueSemanticsAndNameOrderInvariance(tc)
% categories: robustness
    o1 = lsqvce.Options(Estimate="noise", Backend="normal", MaxPasses=3);
    a1 = o1.engineArgs("adjustVCEjoint");
    o1.MaxPasses = 9;
    % tol: exact -- value semantics, no floating point involved
    tc.verifyEqual(a1.nv{find(strcmp(a1.nv, 'MaxIter')) + 1}, 3);
    o2 = lsqvce.Options(MaxPasses=3, Backend="normal", Estimate="noise");
    o3 = lsqvce.Options(Estimate="noise", Backend="normal", MaxPasses=3);
    tc.verifyTrue(isequal(o2, o3), 'Name-Value order must not matter');
    tc.verifyEqual(o2.engineArgs("adjustBlock"), o3.engineArgs("adjustBlock"));
end

function testEngineArgumentLists(tc)
% categories: contract, reference
    o = lsqvce.Options(Estimate="noise", Pool="obsType", MaxPasses=4, Tolerance=1e-3, NumProbes=50, TraceSeed=7);
    a = o.engineArgs("adjustVCEjoint");
    nv = a.nv;
    get = @(name) nv{find(strcmp(nv, name)) + 1};
    tc.verifyEqual(get('NumLags'), 60);
    tc.verifyEqual(get('MaxIter'), 4);
    tc.verifyEqual(get('Tol'), 1e-3);
    tc.verifyEqual(get('NumProbes'), 50);
    tc.verifyEqual(get('TraceSeed'), 7);
    tc.verifyEqual(get('Pool'), "obsType");
    tc.verifyEqual(get('SkipThreshold'), 0.2);
    r = lsqvce.Options(Robust="igg3", RobustOpts=struct('MaxPasses', 12)).engineArgs("adjustRobust");
    tc.verifyEqual(r.nv{find(strcmp(r.nv, 'Influence')) + 1}, "igg3");
    tc.verifyEqual(r.nv{find(strcmp(r.nv, 'MaxIter')) + 1}, 12);
    p = lsqvce.Options(Parallel=struct('Mode', "parfor", 'Threshold', 2)).engineArgs("adjustBlock");
    tc.verifyEqual(p.nv{find(strcmp(p.nv, 'Parallel')) + 1}, "parfor");
    tc.verifyEqual(p.nv{find(strcmp(p.nv, 'ParallelThreshold')) + 1}, 2);
    % WP-125: NoiseEstimation.Whitener reaches the declared psd laws of a single solve
    % and of the stand-alone IRLS, not only the joint estimator's law
    tc.verifyEqual(p.nv{find(strcmp(p.nv, 'PsdMode')) + 1}, "toeplitz");
    w = lsqvce.Options(Robust="huber", NoiseEstimation=struct('Whitener', "ar")).engineArgs("adjustRobust");
    tc.verifyEqual(w.nv{find(strcmp(w.nv, 'PsdMode')) + 1}, "ar");
    id = '';
    try, o.engineArgs("nope"); catch e, id = e.identifier; end
    tc.verifyEqual(id, 'lsqvce:Options:badTarget');
end

function testNameValueOnFitIsTheSameMechanism(tc)
% categories: contract, reference
    % fit(data, Name=Value) == fit(data, Options(Name=Value)): the resolved
    % options in the provenance are identical, and so is the estimate
    rs = RandStream('mt19937ar', 'Seed', 5);
    A = randn(rs, 40, 3);  l = A*[1; -2; 0.5] + 0.01*randn(rs, 40, 1);
    data = struct('A', A, 'l', l);
    R1 = lsqvce.engine.fitDeclaration(data, lsqvce.Options(Backend="normal", Verbose=false));
    R2 = lsqvce.engine.fitDeclaration(data, Backend="normal", Verbose=false);
    R3 = lsqvce.engine.fitDeclaration(data, lsqvce.Options(Verbose=false), Backend="normal");
    % tol: exact -- one code path, one option object after resolution
    tc.verifyEqual(R2.x, R1.x);
    tc.verifyEqual(R3.x, R1.x);
    tc.verifyEqual(R2.meta.options.Backend, "normal");
    tc.verifyEqual(rmfield(R2.meta.options, 'kind'), rmfield(R1.meta.options, 'kind'));
end

function testDisplayMarksDefaults(tc)
% categories: contract | tags: diagnostics
    o = lsqvce.Options();
    o.MaxPasses = 4;
    txt = evalc('disp(o)');
    echoWarnings(txt);   % WP-145: its warnings reach the gate
    tc.verifyTrue(contains(txt, 'lsqvce.Options'));
    tc.verifyTrue(contains(txt, '     MaxPasses'), 'a changed value is listed');
    tc.verifyFalse(contains(txt, '   * MaxPasses'), 'a changed value must NOT carry the star');
    tc.verifyTrue(contains(txt, '   * Backend'), 'a default carries the star');
end

function o = setGroup(o, group, value)
% Assign a group of an Options object (a handle-free value class: returned).
    o.(group) = value;
end
