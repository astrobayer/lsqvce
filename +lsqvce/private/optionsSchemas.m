function registry = optionsSchemas()
%OPTIONSSCHEMAS  The options targets of the toolbox and the schema of each.
%
%   registry = optionsSchemas()
%
%   The ONE authority for the options of the functions of lsqvce: name,
%   default, class, size, range and admitted values (options standard R3). Read
%   by lsqvce.optionSet through the common options engine. A target has the
%   name of its function (a class method: Class_method). The rows were
%   generated from the arguments blocks of main by convertToEngine.py, so they
%   state what the blocks stated; a validator the engine does not state itself
%   is run as it is (iRunValidators).
%
%   SYNTAX
%     registry = optionsSchemas()
%
%   INPUTS
%     none
%
%   OUTPUTS
%     registry  (1,1) struct   one field per target, each a (1,1)
%                              function_handle returning the target's
%                              schema: .name, .version, .fields (n,6) cell
%                              {Name, Default, Class, Size, Description,
%                              Extras}, .rules (m,3) cell
%
%   ERRORS
%     none; the engine checks a schema when it reads it
%     (its badSchema kind)
%
%   ALGORITHM
%     A table of rows; nothing is computed here but derived defaults,
%     which the engine evaluates.
%
%   EXAMPLE
%     r = optionsSchemas(); S = r.("<target>")();   % from lsqvce.optionSet
%
%   See also lsqvce.optionSet.
%
%   Generated 2026-12-18 23:46 UTC by Claude Opus 5.5 (Anthropic); convertToEngine.py.
registry = struct();
    registry.Options = @iTarget_Options;
    registry.BlockAccumulator = @iTarget_BlockAccumulator;
    registry.adjustBlock = @iTarget_adjustBlock;
    registry.adjustNonlinear = @iTarget_adjustNonlinear;
    registry.adjustRobust = @iTarget_adjustRobust;
    registry.adjustVCEjoint = @iTarget_adjustVCEjoint;
    registry.arcVarianceFactors = @iTarget_arcVarianceFactors;
    registry.batchSystem = @iTarget_batchSystem;
    registry.contribution = @iTarget_contribution;
    registry.datum = @iTarget_datum;
    registry.jointModelOpt = @iTarget_jointModelOpt;
    registry.makeLoader = @iTarget_makeLoader;
    registry.mapreduce = @iTarget_mapreduce;
    registry.outliers = @iTarget_outliers;
    registry.psdVCE = @iTarget_psdVCE;
    registry.redundancy = @iTarget_redundancy;
    registry.residuals = @iTarget_residuals;
    registry.sharedProbe = @iTarget_sharedProbe;
    registry.streamContribution = @iTarget_streamContribution;
    registry.traceEstimate = @iTarget_traceEstimate;
    registry.vce = @iTarget_vce;
    registry.verdict_ellipse = @iTarget_verdict_ellipse;
    registry.log_set = @iTarget_log_set;
    registry.verdict_ftest = @iTarget_verdict_ftest;
    registry.verdict_systematic = @iTarget_verdict_systematic;
    registry.verdict_snoop = @iTarget_verdict_snoop;
    registry.verdict_diagnose = @iTarget_verdict_diagnose;
    registry.ar2arma = @iTarget_ar2arma;
    registry.crossCorr = @iTarget_crossCorr;
    registry.dctI = @iTarget_dctI;
    registry.redundancyLags = @iTarget_redundancyLags;
    registry.toeplitzCofactor = @iTarget_toeplitzCofactor;
    registry.Noise_custom = @iTarget_Noise_custom;
    registry.Noise_var = @iTarget_Noise_var;
    registry.Noise_acf = @iTarget_Noise_acf;
    registry.Noise_psd = @iTarget_Noise_psd;
    registry.Noise_arma = @iTarget_Noise_arma;
    registry.Noise_white = @iTarget_Noise_white;
    registry.Results_coefficients = @iTarget_Results_coefficients;
    registry.Results_convergence = @iTarget_Results_convergence;
    registry.Results_compare = @iTarget_Results_compare;
    registry.Results_plot = @iTarget_Results_plot;
    registry.SystemDefinition_addPrior = @iTarget_SystemDefinition_addPrior;
    registry.SystemDefinition_addStream = @iTarget_SystemDefinition_addStream;
    registry.SystemDefinition_addLocal = @iTarget_SystemDefinition_addLocal;
    registry.TaskDefinition_fromBatches = @iTarget_TaskDefinition_fromBatches;
    registry.TaskDefinition_fromMatrices = @iTarget_TaskDefinition_fromMatrices;
    registry.TaskDefinition_addPrior = @iTarget_TaskDefinition_addPrior;
    registry.TaskDefinition_addSystem = @iTarget_TaskDefinition_addSystem;
    registry.TaskDefinition_addCommon = @iTarget_TaskDefinition_addCommon;
    registry.TaskDefinition = @iTarget_TaskDefinition;
    registry.report = @iTarget_report;
    registry.solveContributions = @iTarget_solveContributions;
    registry.solveLinkedDays = @iTarget_solveLinkedDays;
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_BlockAccumulator()
% The options of lsqvce.engine.BlockAccumulator,
% generated from its arguments block by convertToEngine.py.
S.name = "BlockAccumulator";
S.version = 1;
S.fields = {
    "Backend", "qr", "string", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"Allowed", ["normal","qr"]}
    "BatchSize", 20000, "double", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"Min", 0, "MinExclusive", true}
    "BatchOverlap", [], "double", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Reg", "none", "string", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"Allowed", ["none","tikhonov","tsvd","lm","auto"]}
    "RegLambda", 0, "double", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"Min", 0}
    "TruncTol", 1e-10, "double", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"Min", 0, "MinExclusive", true, "Max", 1, "MaxExclusive", true}
    "CondWarn", 1e8, "double", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"Min", 0, "MinExclusive", true}
    "CondAbort", 1e14, "double", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"Min", 0, "MinExclusive", true}
    "LocalBlockSize", [], "double", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "KeepLocal", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {}
    "Verbose", true, "logical", [NaN NaN], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {}
    "Parallel", "serial", "string", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"Allowed", ["serial","parfor","spmd"]}
    "ParallelThreshold", 8, "double", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {"Min", 0}
    "DistributeDays", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.BlockAccumulator", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_adjustBlock()
% The options of lsqvce.engine.adjustBlock,
% generated from its arguments block by convertToEngine.py.
S.name = "adjustBlock";
S.version = 1;
S.fields = {
    "Backend", "qr", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustBlock", ...
        {"Allowed", ["normal","qr"]}
    "PsdMode", "", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustBlock", ...
        {"Allowed", ["","toeplitz","ar","arma"]}
    "Reg", "none", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustBlock", ...
        {"Allowed", ["none","tikhonov","tsvd","lm","auto"]}
    "RegLambda", 0, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustBlock", ...
        {"Min", 0}
    "Parallel", "serial", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustBlock", ...
        {"Allowed", ["serial","parfor","spmd"]}
    "DistributeDays", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.adjustBlock", ...
        {}
    "ParallelThreshold", 8, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustBlock", ...
        {"Integer", true, "Min", 0}
    "Verbose", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.adjustBlock", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_adjustNonlinear()
% The options of lsqvce.engine.adjustNonlinear,
% generated from its arguments block by convertToEngine.py.
S.name = "adjustNonlinear";
S.version = 1;
S.fields = {
    "MaxIter", 20, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "TolX", 1e-8, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {"Min", 0, "MinExclusive", true}
    "TolF", 1e-10, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {"Min", 0, "MinExclusive", true}
    "Lambda0", 1e-6, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {"Min", 0}
    "NoiseFloor", false, "logical", [1 1], ...
        "WP-166: stop at the measured floor of F", ...
        {}
    "Backend", "qr", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {"Allowed", ["normal","qr"]}
    "Parallel", "serial", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {"Allowed", ["serial","parfor","spmd"]}
    "DistributeDays", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {}
    "ParallelThreshold", 8, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {"Integer", true, "Min", 0}
    "Verbose", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {}
    "Groups", strings(1, 0), "string", [1 NaN], ...
        "WP-170: observation-group names; batchFcn -> [J, w, p, g]", ...
        {}
    "EstimateGroups", false, "logical", [1 1], ...
        "WP-170: estimate one variance factor per group", ...
        {}
    "GroupMaxIter", 10, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "GroupTol", 1e-2, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustNonlinear", ...
        {"Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_adjustRobust()
% The options of lsqvce.engine.adjustRobust,
% generated from its arguments block by convertToEngine.py.
S.name = "adjustRobust";
S.version = 1;
S.fields = {
    "Backend", "qr", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {"Allowed", ["normal","qr"]}
    "PsdMode", "", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {"Allowed", ["","toeplitz","ar","arma"]}
    "Influence", "huber", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {"Allowed", ["huber","igg3","bisquare"]}
    "Tuning", [], "double", [NaN NaN], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "MaxIter", 30, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "Tol", 1e-8, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {"Min", 0, "MinExclusive", true}
    "Stall", 1e-3, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {"Min", 0, "Max", realmax}
    "Parallel", "serial", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {"Allowed", ["serial","parfor","spmd"]}
    "DistributeDays", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {}
    "ParallelThreshold", 8, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {"Integer", true, "Min", 0}
    "Verbose", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.adjustRobust", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_adjustVCEjoint()
% The options of lsqvce.engine.adjustVCEjoint,
% generated from its arguments block by convertToEngine.py.
S.name = "adjustVCEjoint";
S.version = 1;
S.fields = {
    "NumLags", 60, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"Integer", true, "Min", 2}
    "S0", [], "double", [NaN NaN], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Sigma2_0", [], "double", [NaN NaN], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "MaxIter", 10, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "Tol", 1e-2, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"Min", 0, "MinExclusive", true}
    "NumProbes", 100, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "TraceSeed", [], "double", [1 1], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "StepSchedule", "none", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"Allowed", ["none","decay"]}
    "AvgTail", 0, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"Integer", true, "Min", 0}
    "SkipThreshold", 0.2, "double", [1 1], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"Min", 0, "Max", 1}
    "Smooth", 0, "double", [1 1], ...
        "R7-22: psdVCE's moving average", ...
        {"Integer", true, "Min", 0}
    "FreezeRedundancy", 0, "double", [1 1], ...
        "R7-22: psdVCE's freeze", ...
        {"Min", 0}
    "Pool", "stream", "string", [1 1], ...
        "WP-157", ...
        {"Allowed", ["all","obsType","stream"]}
    "Influence", "none", "string", [1 1], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {"Allowed", ["none","huber","igg3","bisquare"]}
    "Tuning", [], "double", [NaN NaN], ...
        "tuning constants of the influence ([] = its defaults)", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Verbose", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.adjustVCEjoint", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_arcVarianceFactors()
% The options of lsqvce.engine.arcVarianceFactors,
% generated from its arguments block by convertToEngine.py.
S.name = "arcVarianceFactors";
S.version = 1;
S.fields = {
    "MeanType", "robust", "string", [1 1], ...
        "see the help of lsqvce.engine.arcVarianceFactors", ...
        {"Allowed", ["robust","plain"]}
    "TrimFrac", 0.25, "double", [1 1], ...
        "see the help of lsqvce.engine.arcVarianceFactors", ...
        {"Min", 0, "Max", 0.5, "MaxExclusive", true}
    "ClampEps", 1e-8, "double", [1 1], ...
        "see the help of lsqvce.engine.arcVarianceFactors", ...
        {"Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_batchSystem()
% The options of lsqvce.engine.batchSystem,
% generated from its arguments block by convertToEngine.py.
S.name = "batchSystem";
S.version = 1;
S.fields = {
    "Name", 'batch', "string", [1 NaN], ...
        "see the help of lsqvce.engine.batchSystem", ...
        {}
    "LocalColumns", zeros(1, 0), "double", [1 NaN], ...
        "see the help of lsqvce.engine.batchSystem", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "NumGroups", 0, "double", [1 1], ...
        "see the help of lsqvce.engine.batchSystem", ...
        {"Integer", true, "Min", 0}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_contribution()
% The options of lsqvce.engine.contribution,
% generated from its arguments block by convertToEngine.py.
S.name = "contribution";
S.version = 1;
S.fields = {
    "Level", 1, "double", [1 1], ...
        "see the help of lsqvce.engine.contribution", ...
        {"Allowed", [1 2], "AllowNaN", true}
    "NumProbes", 100, "double", [1 1], ...
        "see the help of lsqvce.engine.contribution", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "TraceSeed", [], "double", [1 1], ...
        "see the help of lsqvce.engine.contribution", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "MinRedundancy", 50, "double", [1 1], ...
        "see the help of lsqvce.engine.contribution", ...
        {"Min", 0, "MinExclusive", true}
    "Verbose", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.contribution", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_datum()
% The options of lsqvce.engine.datum,
% generated from its arguments block by convertToEngine.py.
S.name = "datum";
S.version = 1;
S.fields = {
    "Tol", 1e-10, "double", [1 1], ...
        "see the help of lsqvce.engine.datum", ...
        {"Min", 0, "MinExclusive", true}
    "Verbose", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.datum", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_jointModelOpt()
% The options of lsqvce.engine.jointModelOpt,
% generated from its arguments block by convertToEngine.py.
S.name = "jointModelOpt";
S.version = 1;
S.fields = {
    "PsdMode", "toeplitz", "string", [1 1], ...
        "see the help of lsqvce.engine.jointModelOpt", ...
        {"Allowed", ["toeplitz","ar","arma"]}
    "Sigma", 1, "double", [1 1], ...
        "see the help of lsqvce.engine.jointModelOpt", ...
        {"Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_makeLoader()
% The options of lsqvce.engine.makeLoader,
% generated from its arguments block by convertToEngine.py.
S.name = "makeLoader";
S.version = 1;
S.fields = {
    "ObservationTypes", string.empty, "string", [NaN NaN], ...
        "see the help of lsqvce.engine.makeLoader", ...
        {"AllowEmpty", true}
    "NumLocal", [], "double", [1 1], ...
        "see the help of lsqvce.engine.makeLoader", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "NumCommon", [], "double", [1 1], ...
        "see the help of lsqvce.engine.makeLoader", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Days", [], "double", [NaN NaN], ...
        "see the help of lsqvce.engine.makeLoader", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Name", "", "string", [1 1], ...
        "see the help of lsqvce.engine.makeLoader", ...
        {}
    "Cache", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.makeLoader", ...
        {}
    "ValidityColumns", [], "double", [NaN NaN], ...
        "R5-D8 round 3: [cStart cEnd] columns of localParams holding the", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "NameColumn", 2, "double", [1 1], ...
        "the name column of localParams", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "CacheDays", 1, "double", [1 1], ...
        "R5 M4 4d: built days kept resident;", ...
        {"Min", 0, "MinExclusive", true}
    "Scoped", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.makeLoader", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_mapreduce()
% The options of lsqvce.engine.mapreduce,
% generated from its arguments block by convertToEngine.py.
S.name = "mapreduce";
S.version = 1;
S.fields = {
    "Parallel", "serial", "string", [1 1], ...
        "see the help of lsqvce.engine.mapreduce", ...
        {"Allowed", ["serial","parfor","spmd"]}
    "ParallelThreshold", 8, "double", [1 1], ...
        "see the help of lsqvce.engine.mapreduce", ...
        {"Min", 0}
    "AutoPool", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.mapreduce", ...
        {}
    "Verbose", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.mapreduce", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_outliers()
% The options of lsqvce.engine.outliers,
% generated from its arguments block by convertToEngine.py.
S.name = "outliers";
S.version = 1;
S.fields = {
    "Threshold", 4.0, "double", [1 1], ...
        "see the help of lsqvce.engine.outliers", ...
        {"Min", 0, "MinExclusive", true}
    "RMin", 0.05, "double", [1 1], ...
        "see the help of lsqvce.engine.outliers", ...
        {"Min", 0}
    "Verbose", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.outliers", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_psdVCE()
% The options of lsqvce.engine.psdVCE,
% generated from its arguments block by convertToEngine.py.
S.name = "psdVCE";
S.version = 1;
S.fields = {
    "Gamma", 1, "double", [1 1], ...
        "see the help of lsqvce.engine.psdVCE", ...
        {"Min", 0, "MinExclusive", true, "Max", 1}
    "Smooth", 0, "double", [1 1], ...
        "see the help of lsqvce.engine.psdVCE", ...
        {"Integer", true, "Min", 0}
    "FreezeRedundancy", 0, "double", [1 1], ...
        "see the help of lsqvce.engine.psdVCE", ...
        {"Min", 0}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_redundancy()
% The options of lsqvce.engine.redundancy,
% generated from its arguments block by convertToEngine.py.
S.name = "redundancy";
S.version = 1;
S.fields = {
    "MinRedundancy", 50, "double", [1 1], ...
        "see the help of lsqvce.engine.redundancy", ...
        {"Min", 0, "MinExclusive", true}
    "Collect", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.redundancy", ...
        {}
    "Verbose", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.redundancy", ...
        {}
    "Parallel", "", "string", [1 1], ...
        "see the help of lsqvce.engine.redundancy", ...
        {"Allowed", ["","serial","parfor","spmd"]}
    "TraceMethod", "exact", "string", [1 1], ...
        "see the help of lsqvce.engine.redundancy", ...
        {"Allowed", ["exact","hutchinson"]}
    "NumProbes", 100, "double", [1 1], ...
        "see the help of lsqvce.engine.redundancy", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "TraceSeed", [], "double", [1 1], ...
        "see the help of lsqvce.engine.redundancy", ...
        {"AllowEmpty", true, "AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_residuals()
% The options of lsqvce.engine.residuals,
% generated from its arguments block by convertToEngine.py.
S.name = "residuals";
S.version = 1;
S.fields = {
    "Whitened", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.residuals", ...
        {}
    "Collect", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.residuals", ...
        {}
    "Verbose", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.residuals", ...
        {}
    "Snoop", Inf, "double", [1 1], ...
        "see the help of lsqvce.engine.residuals", ...
        {"Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_sharedProbe()
% The options of lsqvce.engine.sharedProbe,
% generated from its arguments block by convertToEngine.py.
S.name = "sharedProbe";
S.version = 1;
S.fields = {
    "NumProbes", 100, "double", [1 1], ...
        "see the help of lsqvce.engine.sharedProbe", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "TraceSeed", [], "double", [1 1], ...
        "see the help of lsqvce.engine.sharedProbe", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Distribution", "rademacher", "string", [1 1], ...
        "see the help of lsqvce.engine.sharedProbe", ...
        {"Allowed", ["rademacher","gaussian"]}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_streamContribution()
% The options of lsqvce.engine.streamContribution,
% generated from its arguments block by convertToEngine.py.
S.name = "streamContribution";
S.version = 1;
S.fields = {
    "NumProbes", 100, "double", [1 1], ...
        "see the help of lsqvce.engine.streamContribution", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "TraceSeed", [], "double", [1 1], ...
        "see the help of lsqvce.engine.streamContribution", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "WantDiag", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.streamContribution", ...
        {}
    "Verbose", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.streamContribution", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_traceEstimate()
% The options of lsqvce.engine.traceEstimate,
% generated from its arguments block by convertToEngine.py.
S.name = "traceEstimate";
S.version = 1;
S.fields = {
    "NumProbes", 100, "double", [1 1], ...
        "see the help of lsqvce.engine.traceEstimate", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "Size", [], "double", [1 1], ...
        "see the help of lsqvce.engine.traceEstimate", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "TraceSeed", [], "double", [1 1], ...
        "see the help of lsqvce.engine.traceEstimate", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Distribution", "rademacher", "string", [1 1], ...
        "see the help of lsqvce.engine.traceEstimate", ...
        {"Allowed", ["rademacher","gaussian"]}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_vce()
% The options of lsqvce.engine.vce,
% generated from its arguments block by convertToEngine.py.
S.name = "vce";
S.version = 1;
S.fields = {
    "InitialSigma", [], "double", [NaN NaN], ...
        "see the help of lsqvce.engine.vce", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "MaxIter", 8, "double", [1 1], ...
        "see the help of lsqvce.engine.vce", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "Tol", 1e-3, "double", [1 1], ...
        "see the help of lsqvce.engine.vce", ...
        {"Min", 0, "MinExclusive", true}
    "MinRedundancy", 50, "double", [1 1], ...
        "see the help of lsqvce.engine.vce", ...
        {"Min", 0, "MinExclusive", true}
    "FreezeR", 1, "double", [1 1], ...
        "see the help of lsqvce.engine.vce", ...
        {"Min", 0, "MinExclusive", true}
    "Verbose", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.vce", ...
        {}
    "TraceMethod", "exact", "string", [1 1], ...
        "see the help of lsqvce.engine.vce", ...
        {"Allowed", ["exact","hutchinson"]}
    "NumProbes", 100, "double", [1 1], ...
        "see the help of lsqvce.engine.vce", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "TraceSeed", [], "double", [1 1], ...
        "see the help of lsqvce.engine.vce", ...
        {"AllowEmpty", true, "AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_verdict_ellipse()
% The options of lsqvce.engine.verdict.ellipse,
% generated from its arguments block by convertToEngine.py.
S.name = "verdict_ellipse";
S.version = 1;
S.fields = {
    "Conf", 0.95, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.ellipse", ...
        {"Min", 0, "MinExclusive", true, "Max", 1, "MaxExclusive", true}
    "Scale", "aposteriori", "string", [1 1], ...
        "see the help of lsqvce.engine.verdict.ellipse", ...
        {"Allowed", ["apriori","aposteriori"]}
    "NPts", 200, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.ellipse", ...
        {"Min", 8}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_verdict_ftest()
% The options of lsqvce.engine.verdict.ftest,
% generated from its arguments block by convertToEngine.py.
S.name = "verdict_ftest";
S.version = 1;
S.fields = {
    "Alpha", 0.05, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.ftest", ...
        {"Min", 0, "MinExclusive", true, "Max", 1, "MaxExclusive", true}
    "Verbose", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.verdict.ftest", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_log_set()
% The options of lsqvce.util.log.set (10.0.0: they had an inputParser). Empty = leave as is.
% 10.1.0 (R8): FileID and ShowOnScreen, formerly fid and screen.
S.name = "log_set";
S.version = 1;
S.fields = {
    "FileID", [], "double", [1 1], ...
        "the file identifier the log writes to (1: the Command Window; -1: none)", ...
        {"AllowEmpty", true, "Aliases", "fid", "DeprecatedSince", "10.1.0"}
    "ShowOnScreen", [], "logical", [1 1], ...
        "whether the log also writes to the Command Window", ...
        {"AllowEmpty", true, "Aliases", "screen", "DeprecatedSince", "10.1.0"}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_verdict_systematic()
% The options of lsqvce.engine.verdict.systematic,
% generated from its arguments block by convertToEngine.py.
S.name = "verdict_systematic";
S.version = 1;
S.fields = {
    "NBins", 10, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.systematic", ...
        {"Min", 2}
    "Lags", 10, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.systematic", ...
        {"Min", 1}
    "Alpha", 0.01, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.systematic", ...
        {"Min", 0, "MinExclusive", true, "Max", 1, "MaxExclusive", true}
    "Verbose", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.verdict.systematic", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_verdict_snoop()
% The options of lsqvce.engine.verdict.snoop,
% generated from its arguments block by convertToEngine.py.
S.name = "verdict_snoop";
S.version = 1;
S.fields = {
    "MaxReject", [], "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.snoop", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "RMinReject", 0.10, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.snoop", ...
        {"Min", 0, "Max", 1}
    "Alpha", 1e-3, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.snoop", ...
        {"Min", 0, "MinExclusive", true, "Max", 1, "MaxExclusive", true}
    "Bonferroni", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.verdict.snoop", ...
        {}
    "Reaccumulate", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.verdict.snoop", ...
        {}
    "Verbose", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.verdict.snoop", ...
        {}
    "NBatch", [], "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.snoop", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Test", "pope", "string", [1 1], ...
        "see the help of lsqvce.engine.verdict.snoop", ...
        {"Allowed", ["pope","mad"]}
    "Force", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.verdict.snoop", ...
        {}
    "MaxRejectFrac", 0.25, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.snoop", ...
        {"Min", 0, "MinExclusive", true, "Max", 1}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_verdict_diagnose()
% The options of lsqvce.engine.verdict.diagnose,
% generated from its arguments block by convertToEngine.py.
S.name = "verdict_diagnose";
S.version = 1;
S.fields = {
    "NBatch", [], "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.diagnose", ...
        {"AllowEmpty", true, "AllowNaN", true}
    "Alpha", 1e-3, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.diagnose", ...
        {"Min", 0, "MinExclusive", true, "Max", 1, "MaxExclusive", true}
    "Bonferroni", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.verdict.diagnose", ...
        {}
    "Beta", 0.20, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.diagnose", ...
        {"Min", 0, "MinExclusive", true, "Max", 1, "MaxExclusive", true}
    "RMin", 0.01, "double", [1 1], ...
        "R7-35: Options.Diagnostics.RMin's value", ...
        {"Min", 0}
    "RWeak", 0.10, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.diagnose", ...
        {"Min", 0, "Max", 1}
    "Test", "auto", "string", [1 1], ...
        "see the help of lsqvce.engine.verdict.diagnose", ...
        {"Allowed", ["auto","pope","baarda","mad","none"]}
    "RobustCheck", true, "logical", [1 1], ...
        "see the help of lsqvce.engine.verdict.diagnose", ...
        {}
    "Store", "all", "string", [1 1], ...
        "see the help of lsqvce.engine.verdict.diagnose", ...
        {"Allowed", ["all","flagged","none"]}
    "NWorst", 1000, "double", [1 1], ...
        "see the help of lsqvce.engine.verdict.diagnose", ...
        {"Min", 0}
    "Progress", false, "logical", [1 1], ...
        "see the help of lsqvce.engine.verdict.diagnose", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_ar2arma()
% The options of lsqvce.kernel.ar2arma,
% generated from its arguments block by convertToEngine.py.
S.name = "ar2arma";
S.version = 1;
S.fields = {
    "ArmaP", 10, "double", [NaN NaN], ...
        "see the help of lsqvce.kernel.ar2arma", ...
        {"AllowNaN", true}
    "ArmaN", 4096, "double", [NaN NaN], ...
        "see the help of lsqvce.kernel.ar2arma", ...
        {"AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_crossCorr()
% The options of lsqvce.kernel.crossCorr,
% generated from its arguments block by convertToEngine.py.
S.name = "crossCorr";
S.version = 1;
S.fields = {
    "MaxLag", 20, "double", [1 1], ...
        "see the help of lsqvce.kernel.crossCorr", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    "Alpha", 0.05, "double", [1 1], ...
        "see the help of lsqvce.kernel.crossCorr", ...
        {"Min", 0, "MinExclusive", true, "Max", 1, "MaxExclusive", true}
    "Plot", false, "logical", [1 1], ...
        "see the help of lsqvce.kernel.crossCorr", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_dctI()
% The options of lsqvce.kernel.dctI,
% generated from its arguments block by convertToEngine.py.
S.name = "dctI";
S.version = 1;
S.fields = {
    "Norm", "ortho", "string", [1 1], ...
        "see the help of lsqvce.kernel.dctI", ...
        {"Allowed", ["ortho","ellmer"]}
    "Inverse", false, "logical", [1 1], ...
        "see the help of lsqvce.kernel.dctI", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_redundancyLags()
% The options of lsqvce.kernel.redundancyLags,
% generated from its arguments block by convertToEngine.py.
S.name = "redundancyLags";
S.version = 1;
S.fields = {
    "WantRbar", false, "logical", [1 1], ...
        "see the help of lsqvce.kernel.redundancyLags", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_toeplitzCofactor()
% The options of lsqvce.kernel.toeplitzCofactor,
% generated from its arguments block by convertToEngine.py.
S.name = "toeplitzCofactor";
S.version = 1;
S.fields = {
    "Form", "dense", "string", [1 1], ...
        "see the help of lsqvce.kernel.toeplitzCofactor", ...
        {"Allowed", ["dense","apply"]}
    "Check", true, "logical", [1 1], ...
        "see the help of lsqvce.kernel.toeplitzCofactor", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Noise_custom()
% The options of lsqvce.Noise.custom,
% generated from its arguments block by convertToEngine.py.
S.name = "Noise_custom";
S.version = 1;
S.fields = {
    "MaxDenseArc", [], "double", [1 1], ...
        "see the help of lsqvce.Noise.custom", ...
        {"AllowEmpty", true, "Integer", true, "Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Noise_var()
% The options of lsqvce.Noise.var,
% generated from its arguments block by convertToEngine.py.
S.name = "Noise_var";
S.version = 1;
S.fields = {
    "MaxDenseArc", [], "double", [1 1], ...
        "see the help of lsqvce.Noise.var", ...
        {"AllowEmpty", true, "Integer", true, "Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Noise_acf()
% The options of lsqvce.Noise.acf,
% generated from its arguments block by convertToEngine.py.
S.name = "Noise_acf";
S.version = 1;
S.fields = {
    "MaxDenseArc", [], "double", [1 1], ...
        "see the help of lsqvce.Noise.acf", ...
        {"AllowEmpty", true, "Integer", true, "Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Noise_psd()
% The options of lsqvce.Noise.psd,
% generated from its arguments block by convertToEngine.py.
S.name = "Noise_psd";
S.version = 1;
S.fields = {
    "MaxDenseArc", [], "double", [1 1], ...
        "see the help of lsqvce.Noise.psd", ...
        {"AllowEmpty", true, "Integer", true, "Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Noise_arma()
% The options of lsqvce.Noise.arma,
% generated from its arguments block by convertToEngine.py.
S.name = "Noise_arma";
S.version = 1;
S.fields = {
    "MA", 1, "double", [1 NaN], ...
        "see the help of lsqvce.Noise.arma", ...
        {"Min", -realmax, "Max", realmax, ...
            "Validate", @(v) iRunValidators(v, {@(v) mustBeNonempty(v)})}
    "MaxDenseArc", [], "double", [1 1], ...
        "see the help of lsqvce.Noise.arma", ...
        {"AllowEmpty", true, "Integer", true, "Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Noise_white()
% The options of lsqvce.Noise.white,
% generated from its arguments block by convertToEngine.py.
S.name = "Noise_white";
S.version = 1;
S.fields = {
    "MaxDenseArc", [], "double", [1 1], ...
        "see the help of lsqvce.Noise.white", ...
        {"AllowEmpty", true, "Integer", true, "Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Results_coefficients()
% The options of lsqvce.Results.coefficients,
% generated from its arguments block by convertToEngine.py.
S.name = "Results_coefficients";
S.version = 1;
S.fields = {
    "Alpha", 0.05, "double", [1 1], ...
        "see the help of lsqvce.Results.coefficients", ...
        {"Min", 0, "MinExclusive", true, "Max", 1, "MaxExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Results_convergence()
% The options of lsqvce.Results.convergence,
% generated from its arguments block by convertToEngine.py.
S.name = "Results_convergence";
S.version = 1;
S.fields = {
    "Plot", false, "logical", [1 1], ...
        "see the help of lsqvce.Results.convergence", ...
        {}
    "Stream", "", "string", [1 1], ...
        "see the help of lsqvce.Results.convergence", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Results_compare()
% The options of lsqvce.Results.compare,
% generated from its arguments block by convertToEngine.py.
S.name = "Results_compare";
S.version = 1;
S.fields = {
    "Alpha", 0.05, "double", [1 1], ...
        "see the help of lsqvce.Results.compare", ...
        {"Min", 0, "MinExclusive", true, "Max", 1, "MaxExclusive", true}
    "Verbose", false, "logical", [1 1], ...
        "see the help of lsqvce.Results.compare", ...
        {}
    "FileID", [], "double", [1 1], ...
        "file identifier from fopen the messages go to for this call ([]: lsqvce.util.log's)", ...
        {"AllowEmpty", true, "Integer", true}
    "ShowOnScreen", [], "logical", [1 1], ...
        "print the messages on screen for this call ([]: lsqvce.util.log's)", ...
        {"AllowEmpty", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Results_plot()
% The options of lsqvce.Results.plot,
% generated from its arguments block by convertToEngine.py.
S.name = "Results_plot";
S.version = 1;
S.fields = {
    "Stream", "", "string", [1 1], ...
        "see the help of lsqvce.Results.plot", ...
        {}
    "Visible", true, "logical", [1 1], ...
        "see the help of lsqvce.Results.plot", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_SystemDefinition_addPrior()
% The options of lsqvce.SystemDefinition.addPrior,
% generated from its arguments block by convertToEngine.py.
S.name = "SystemDefinition_addPrior";
S.version = 1;
S.fields = {
    "On", "", "string", [1 1], ...
        "see the help of lsqvce.SystemDefinition.addPrior", ...
        {}
    "Sigma", [], "double", [1 1], ...
        "see the help of lsqvce.SystemDefinition.addPrior", ...
        {"AllowEmpty", true, "Min", 0, "MinExclusive", true, "Max", realmax}
    "Estimate", "none", "string", [1 1], ...
        "see the help of lsqvce.SystemDefinition.addPrior", ...
        {"Allowed", ["none", "scale"]}
    "From", 1, "double", [1 1], ...
        "see the help of lsqvce.SystemDefinition.addPrior", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_SystemDefinition_addStream()
% The options of lsqvce.SystemDefinition.addStream,
% generated from its arguments block by convertToEngine.py.
S.name = "SystemDefinition_addStream";
S.version = 1;
S.fields = {
    "Estimate", string.empty, "string", [1 1], ...
        "see the help of lsqvce.SystemDefinition.addStream", ...
        {"AllowEmpty", true, "Allowed", ["law", "scale", "none"]}
    "ArcFactors", logical.empty, "logical", [1 1], ...
        "see the help of lsqvce.SystemDefinition.addStream", ...
        {"AllowEmpty", true}
    "Axes", 1, "double", [1 1], ...
        "see the help of lsqvce.SystemDefinition.addStream", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_SystemDefinition_addLocal()
% The options of lsqvce.SystemDefinition.addLocal,
% generated from its arguments block by convertToEngine.py.
S.name = "SystemDefinition_addLocal";
S.version = 1;
S.fields = {
    "Scope", "arc", "string", [1 1], ...
        "see the help of lsqvce.SystemDefinition.addLocal", ...
        {"Allowed", ["arc", "day", "system"]}
    "Valid", [], "double", [NaN NaN], ...
        "see the help of lsqvce.SystemDefinition.addLocal", ...
        {"AllowEmpty", true, "AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_TaskDefinition_fromBatches()
% The options of lsqvce.TaskDefinition.fromBatches,
% generated from its arguments block by convertToEngine.py.
S.name = "TaskDefinition_fromBatches";
S.version = 1;
S.fields = {
    "NumBatches", [], "double", [1 1], ...
        "see the help of lsqvce.TaskDefinition.fromBatches", ...
        {"AllowEmpty", true, "Integer", true, "Min", 0, "MinExclusive", true}
    "NumUnknowns", [], "double", [1 1], ...
        "see the help of lsqvce.TaskDefinition.fromBatches", ...
        {"AllowEmpty", true, "Integer", true, "Min", 0, "MinExclusive", true}
    "Groups", strings(1, 0), "string", [1 NaN], ...
        "see the help of lsqvce.TaskDefinition.fromBatches", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_TaskDefinition_fromMatrices()
% The options of lsqvce.TaskDefinition.fromMatrices,
% generated from its arguments block by convertToEngine.py.
S.name = "TaskDefinition_fromMatrices";
S.version = 1;
S.fields = cell(0, 6);   % no choices left: Weights is data (it grows with the data)
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_TaskDefinition_addPrior()
% The options of lsqvce.TaskDefinition.addPrior,
% generated from its arguments block by convertToEngine.py.
S.name = "TaskDefinition_addPrior";
S.version = 1;
S.fields = {
    "On", "", "string", [1 1], ...
        "see the help of lsqvce.TaskDefinition.addPrior", ...
        {}
    "Sigma", [], "double", [1 1], ...
        "see the help of lsqvce.TaskDefinition.addPrior", ...
        {"AllowEmpty", true, "Min", 0, "MinExclusive", true, "Max", realmax}
    "Estimate", "none", "string", [1 1], ...
        "see the help of lsqvce.TaskDefinition.addPrior", ...
        {"Allowed", ["none", "scale"]}
    "From", 1, "double", [1 1], ...
        "see the help of lsqvce.TaskDefinition.addPrior", ...
        {"Integer", true, "Min", 0, "MinExclusive", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_TaskDefinition_addSystem()
% The options of lsqvce.TaskDefinition.addSystem,
% generated from its arguments block by convertToEngine.py.
S.name = "TaskDefinition_addSystem";
S.version = 1;
S.fields = {
    "Days", [], "double", [NaN NaN], ...
        "see the help of lsqvce.TaskDefinition.addSystem", ...
        {"AllowEmpty", true, "Integer", true, "Min", -realmax, "Max", realmax}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_TaskDefinition_addCommon()
% The options of lsqvce.TaskDefinition.addCommon,
% generated from its arguments block by convertToEngine.py.
S.name = "TaskDefinition_addCommon";
S.version = 1;
S.fields = {
    "Scope", "common", "string", [1 1], ...
        "see the help of lsqvce.TaskDefinition.addCommon", ...
        {"Allowed", ["common", "day"]}
    "Valid", [], "double", [NaN NaN], ...
        "see the help of lsqvce.TaskDefinition.addCommon", ...
        {"AllowEmpty", true, "AllowNaN", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_TaskDefinition()
% The options of lsqvce.TaskDefinition,
% generated from its arguments block by convertToEngine.py.
S.name = "TaskDefinition";
S.version = 1;
S.fields = {
    "Days", [], "double", [NaN NaN], ...
        "see the help of lsqvce.TaskDefinition", ...
        {"AllowEmpty", true, "Integer", true, "Min", -realmax, "Max", realmax}
    "Name", "", "string", [1 1], ...
        "see the help of lsqvce.TaskDefinition", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_report()
% The options of lsqvce.report,
% generated from its arguments block by convertToEngine.py.
S.name = "report";
S.version = 1;
S.fields = {
    "Verbose", true, "logical", [1 1], ...
        "see the help of lsqvce.report", ...
        {}
    "Width", 78, "double", [1 1], ...
        "see the help of lsqvce.report", ...
        {"Min", 40}
    "FileID", [], "double", [1 1], ...
        "file identifier from fopen the messages go to for this call ([]: lsqvce.util.log's)", ...
        {"AllowEmpty", true, "Integer", true}
    "ShowOnScreen", [], "logical", [1 1], ...
        "print the messages on screen for this call ([]: lsqvce.util.log's)", ...
        {"AllowEmpty", true}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_solveContributions()
% The options of lsqvce.solveContributions,
% generated from its arguments block by convertToEngine.py.
S.name = "solveContributions";
S.version = 1;
S.fields = {
    "Locals", false, "logical", [1 1], ...
        "see the help of lsqvce.solveContributions", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_solveLinkedDays()
% The options of lsqvce.solveLinkedDays (WP-212).
S.name = "solveLinkedDays";
S.version = 1;
S.fields = {
    "Days", [], "double", [NaN NaN], ...
        "see the help of lsqvce.solveLinkedDays", ...
        {}
    "Probe", [], "double", [NaN NaN], ...
        "see the help of lsqvce.solveLinkedDays", ...
        {}
    };
S.rules = cell(0, 3);
end

% ------------------------------------------------------------------------------------------------
function S = iTarget_Options()
% The options of lsqvce.Options and lsqvce.fit (written by hand from the class's properties
% and group defaults, which this schema now holds: one authority). The class keeps its
% property validation and its validate method, with their documented identifiers
% (lsqvce:Options:badGrid, :badVerbose, :badWhitener, :badGroupField). OnPass is data.
S.name = "Options";
S.version = 1;
see = "see the help of lsqvce.Options";
positive = {"Min", 0, "MinExclusive", true};
S.fields = {
    "Estimate", "none", "string", [1 1], see, {"Allowed", ["none" "noise"]}
    "Pool", "stream", "string", [1 1], see, {"Allowed", ["all" "obsType" "stream"]}
    "ArcFactors", true, "logical", [1 1], see, {}
    "Robust", "none", "string", [1 1], see, {"Allowed", ["none" "huber" "igg3" "bisquare"]}
    "MaxPasses", 10, "double", [1 1], see, [positive, {"Integer", true}]
    "Tolerance", 1e-2, "double", [1 1], see, positive
    "Backend", "qr", "string", [1 1], see, {"Allowed", ["qr" "normal"]}
    "NumProbes", 100, "double", [1 1], see, [positive, {"Integer", true}]
    "TraceSeed", [], "double", [NaN NaN], see, {"AllowEmpty", true, "AllowNaN", true}
    "CacheDays", 1, "double", [1 1], see, positive
    "Verbose", false, ["logical" "double"], [NaN NaN], see, {"AllowNaN", true, "AllowEmpty", true}
    "FileID", [], "double", [1 1], see, {"AllowEmpty", true, "Integer", true}
    "ShowOnScreen", [], "logical", [1 1], see, {"AllowEmpty", true}
    "NoiseEstimation", [], "struct", [1 1], see, {"Sub", iNoiseEstimation()}
    "RobustOpts", [], "struct", [1 1], see, {"Sub", iRobustOpts()}
    "Diagnostics", [], "struct", [1 1], see, {"Sub", iDiagnostics()}
    "Parallel", [], "struct", [1 1], see, {"Sub", iParallel()}
    "GaussNewton", [], "struct", [1 1], see, {"Sub", iGaussNewton()}
    };
S.rules = cell(0, 3);
end

function S = iNoiseEstimation()
% Grid and Whitener are checked by lsqvce.Options/validate (badGrid, badWhitener: the
% whitener in any case), so only their class is stated here.
S.name = "Options.NoiseEstimation";
S.version = 1;
see = "see the help of lsqvce.Options, NoiseEstimation";
S.fields = {
    "Grid", 60, "double", [NaN NaN], see, {"AllowNaN", true, "AllowEmpty", true}
    "Whitener", "toeplitz", "string", [NaN NaN], see, {"AllowEmpty", true}
    "Smooth", 1, "double", [NaN NaN], see, {"AllowNaN", true}
    "FreezeRedundancy", 1, "double", [NaN NaN], see, {"AllowNaN", true}
    "SkipThreshold", 0.2, "double", [NaN NaN], see, {"AllowNaN", true}
    };
S.rules = cell(0, 3);
end

function S = iRobustOpts()
S.name = "Options.RobustOpts";
S.version = 1;
see = "see the help of lsqvce.Options, RobustOpts";
S.fields = {
    "Tuning", [], "double", [NaN NaN], see, {"AllowEmpty", true, "AllowNaN", true}
    "MaxPasses", 30, "double", [NaN NaN], see, {"AllowNaN", true}
    "Tolerance", 1e-8, "double", [NaN NaN], see, {"AllowNaN", true}
    "Stall", 1e-3, "double", [NaN NaN], see, {"AllowNaN", true}
    };
S.rules = cell(0, 3);
end

function S = iDiagnostics()
S.name = "Options.Diagnostics";
S.version = 1;
see = "see the help of lsqvce.Options, Diagnostics";
S.fields = {
    "Alpha", 1e-3, "double", [NaN NaN], see, {"AllowNaN", true}
    "Bonferroni", true, "logical", [NaN NaN], see, {}
    "Beta", 0.2, "double", [NaN NaN], see, {"AllowNaN", true}
    "RMin", 0.01, "double", [NaN NaN], see, {"AllowNaN", true}
    "RWeak", 0.1, "double", [NaN NaN], see, {"AllowNaN", true}
    "Test", "auto", "string", [NaN NaN], see, {}
    "RobustCheck", true, "logical", [NaN NaN], see, {}
    "Store", "all", "string", [NaN NaN], see, {}
    "NWorst", 1000, "double", [NaN NaN], see, {"AllowNaN", true}
    };
S.rules = cell(0, 3);
end

function S = iParallel()
S.name = "Options.Parallel";
S.version = 1;
see = "see the help of lsqvce.Options, Parallel";
S.fields = {
    "Mode", "serial", "string", [NaN NaN], see, {}
    "DistributeDays", false, "logical", [NaN NaN], see, {}
    "Threshold", 8, "double", [NaN NaN], see, {"AllowNaN", true}
    };
S.rules = cell(0, 3);
end

function S = iGaussNewton()
S.name = "Options.GaussNewton";
S.version = 1;
see = "see the help of lsqvce.Options, GaussNewton";
S.fields = {
    "TolF", 1e-10, "double", [NaN NaN], see, {"AllowNaN", true}
    "Lambda0", 1e-6, "double", [NaN NaN], see, {"AllowNaN", true}
    "NoiseFloor", false, "logical", [NaN NaN], see, {}
    };
S.rules = cell(0, 3);
end

% ---------------------------------------------------------------------------------------------
function why = iRunValidators(v, checks)
% The MATLAB validators the engine does not state itself, run in order: "" or the first
% message (the engine raises it as <toolbox>:options:badValue).
why = "";
for k = 1:numel(checks)
    try
        checks{k}(v);
    catch err
        why = string(err.message);
        return
    end
end
end

