function varargout = optionSet(target, varargin)
%LSQVCE.OPTIONSET  Complete, check and stamp the options of a function.
%
%   targets = LSQVCE.OPTIONSET() lists the options targets: one per function or
%   method that takes name-value options (named after it; a method Class_method),
%   and "Options", the settings of lsqvce.Options and lsqvce.fit.
%
%   opts = LSQVCE.OPTIONSET(target, Name, Value, ...) returns every option of
%   TARGET, with its default where none was given, checked against the target's
%   schema and stamped (opts.meta, with a SHA-256 of the content).
%
%   opts = LSQVCE.OPTIONSET(target, partial, Name, Value, ...) completes a struct
%   of options given so far; the pairs win over the struct.
%
%   T = LSQVCE.OPTIONSET(target, "-doc") returns the table of the options.
%
%   Every function of the toolbox completes and checks its options in the same
%   way on entry (the options standard of the astrobayer toolboxes, ci-admin
%   docs/OPTIONS_STANDARD.md), so this function is needed only to prepare,
%   inspect, save or reuse them:
%       o = lsqvce.optionSet("Options", "Estimate", "noise", "NoiseEstimation.Grid", 16);
%       R = lsqvce.fit(task, o);
%   What a function takes as data (a TaskDefinition, a Noise law, a function
%   handle such as OnPass) is no option and is not in opts.
%
%   INPUT
%     target    1x1 string   a target; omitted: the list of targets
%     partial   1x1 struct   options given so far, possibly stamped
%     Name      1x1 string   an option of the target, exact and case-sensitive
%                            ("Group.Field" for a field of a group), or a flag:
%                            "-doc", "-save" file, "-load" file, "-preset" name
%     Value     any          its value
%
%   OUTPUT
%     opts      1x1 struct   every option in the schema's order, and .meta:
%                            target, schemaVersion, engine, level, assumed (the
%                            options taken from defaults), hash
%     targets   1xn string   the targets
%     T         nx6 table    Name, Class, Size, Default, Kind, Description
%
%   ACCURACY
%     Not applicable: values are passed on unchanged; a number of another class
%     is converted only when the conversion is exact.
%
%   ERRORS
%     Options: lsqvce:options:<kind>, the kinds of the common options engine
%     (unknownTarget, unknownName with the nearest name, badType, badSize,
%     badRange, notAllowed, badValue, badCall); several problems of one call are
%     one error, each a cause (ME.cause{k}).
%
%   EXAMPLE
%     targets = lsqvce.optionSet();
%     T = lsqvce.optionSet("Options", "-doc");
%
%   See also LSQVCE.OPTIONS, LSQVCE.FIT
%
%   Created 2026-12-18 (CET, UTC+01:00) for the options standard.
%   With assistance from Claude (Anthropic), model Claude Opus 5.5.
    arguments
        target = ""
    end
    arguments (Repeating)
        varargin
    end
    out = optionsEngine(optionsSchemas(), "lsqvce", target, varargin{:});
    if nargout == 0 && istable(out)
        lsqvce.internal.logbook(formattedDisplayText(out));   % R8
    else
        varargout{1} = out;
    end
end
