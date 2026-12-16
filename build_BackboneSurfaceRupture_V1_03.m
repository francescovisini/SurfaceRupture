%% =========================================================================
%  BUILD_BACKBONESURFACERUPTURE (v1.0.3)
%
%  Backbone Surface Rupture (BSR) Reconstruction Tool
%  Vector-graph framework for reconstructing a continuous, ordered principal
%  surface rupture from mapped principal-fault traces.
%
%  Release v1.0.3 (tested in MATLAB R2025b):
%  - Preserves the exact v1.0.2 vector-graph reconstruction and ranking solver;
%  - Integrates automated A-D observational-support classes (FractionOnTRACE),
%    independent ReconstructionStatus (COMPLETE / PARTIAL / NO_PATH),
%    two-stage competitive-pool CandidateUniqueness
%    (UNIQUE_WITHIN_COMPETITIVE_POOL / AMBIGUOUS), non-destructive GAP-TRACE
%    intersection auditing, and FailureModes diagnostics;
%  - Exports explicit inferred-length decomposition (observed TRACE, explicit
%    GAP, synthetic pre-merge TRACE, residual junctions, and implicit joins);
%  - Fixes fallback-bridge EdgeID accounting (non-geometric audit fix);
%  - Distinguishes observed vs. synthetic pre-merge TRACE segments in figures;
%  - Logs NO_PATH and INVALID_INPUT runs into BSR_summary.csv and
%    BSR_quality_classes.csv with uniform NaN LengthBalancePass.
%
%  QUICK START
%  -----------
%  1. Set 'ruptureShp' in the USER SETTINGS section below to point to your
%     input polyline shapefile (e.g., SURE 2.0 or any custom fault map).
%  2. Configure 'eventField', 'principalClassField', and
%     'principalClassValue' to match the attribute table of your shapefile
%     (or leave 'principalClassField' empty to use all features).
%  3. Run the script in MATLAB. Results are written to 'outDir', with one
%     subfolder per earthquake (IdE_<ID>/) plus a global summary CSV.
%
%  METHOD OVERVIEW
%  ---------------
%  Unlike raster least-cost-path approaches, this algorithm operates directly
%  on the input vector polylines without rasterization or geometric smoothing:
%    1) Cleans duplicate vertices while keeping mapped coordinates exact;
%    2) Identifies original trace tips, dynamic tip-to-trace junctions, and
%       Douglas-Peucker significant vertices as graph nodes;
%    3) Splits graph edges at nodes while preserving exact original polyline
%       geometry and length along every observed segment;
%    4) Connects nearby traces via selective adaptive attachments and
%       admissible straight-line artificial gaps (up to 'maxGap_m');
%    5) Searches for minimum-travel-time paths between opposite rupture
%       terminations on a directional state graph (forbidding sharp turns
%       above 'maximumAllowedTurn_deg');
%    6) Ranks valid candidate paths lexicographically by:
%         (1) global rupture extent completion,
%         (2) network observed principal-trace coverage (L_TRACE / L_Rank1,net),
%         (3) minimum number of artificial connections,
%         (4) minimum maximum artificial connection length,
%         (5) minimum total artificial connection length,
%         (6) minimum mean turn angle,
%         (7) minimum backtracking fraction, and
%         (8) minimum weighted travel time;
%    7) Exports the selected BSR geometry, normalized along-strike distance
%       (x/L), candidate diagnostics, trace-usage audit, and summary figures.
%
%  INPUT REQUIREMENTS
%  ------------------
%  - MATLAB with Mapping Toolbox ('shaperead').
%  - Optional: Parallel Computing Toolbox (automatically falls back to serial
%    execution if unavailable).
%  - Polyline shapefile (.shp) in either geographic coordinates (WGS84
%    Longitude/Latitude in degrees) or projected metric coordinates (e.g.,
%    UTM in meters).
%  - Optional event metadata spreadsheet (.xlsx) containing columns:
%    'IdE', 'Name', 'Mw', 'Focal mechanism'.
%
%  OUTPUT FILES (written to <outDir>/IdE_<ID>/)
%  -------------------------------------------
%  - BSR_IdE_<ID>.csv              Ordered BSR vertices, cumulative distance,
%                                  and normalized along-strike position x/L.
%  - BSR_edges_IdE_<ID>.csv        Ordered graph edges forming the BSR.
%  - BSR_nodes_IdE_<ID>.csv        Nodes of the reconstructed vector graph.
%  - BSR_all_edges_IdE_<ID>.csv    All trace, junction, and gap graph edges.
%  - BSR_candidates_IdE_<ID>.csv   All valid candidate paths and metrics.
%  - BSR_selection_IdE_<ID>.txt    Step-by-step lexicographic selection log.
%  - BSR_trace_usage_audit_IdE_<ID>.csv
%                                  Classification of every input trace
%                                  (NOTUSED, PARTIALLY_USED, COMPLETELY_USED,
%                                  or INTERSECT).
%  - BSR_implicit_joins_IdE_<ID>.csv & BSR_length_audit_IdE_<ID>.csv
%                                  Sub-tolerance join and length accounting.
%  - BSR_IdE_<ID>.png / .fig       Diagnostic map of the selected BSR.
%  - BSR_IdE_<ID>.mat              Full MATLAB workspace structures.
%  - <outDir>/BSR_summary.csv      Global summary table across all events
%                                  (including NO_PATH runs).
%  - <outDir>/BSR_quality_classes.csv
%                                  Reviewer-facing quality diagnostics table
%                                  (ObservationalSupport_AD, ReconstructionStatus,
%                                  CandidateUniqueness, FailureModes, and full
%                                  length-accounting decomposition).
%
%  LICENSE & CITATION
%  ------------------
%  Distributed under the MIT License.
%  Please cite Visini (2026), Seismological Research Letters, when using
%  this methodology or software in scientific publications.
% =========================================================================

clearvars -except BSR_EXTERNAL_OVERRIDE;
clc;
close all;

%% =========================================================================
%  USER SETTINGS
% =========================================================================

% Resolve the folder containing this script so relative paths work from any
% MATLAB working directory (falls back to current folder if run interactively).
scriptDir = fileparts(mfilename('fullpath'));
if isempty(scriptDir)
    scriptDir = pwd;
end

% -------------------------------------------------------------------------
% 1. INPUT DATA & ATTRIBUTE MAPPING
% -------------------------------------------------------------------------

% Path to the input surface-rupture polyline shapefile.
ruptureShp = fullfile(scriptDir, ...
    'SURE-main', ...
    'SURE2.0_ruptures', ...
    'SURE2.0_ruptures.shp');

% Optional event metadata Excel file (columns: IdE, Name, Mw, Focal mechanism).
% If missing, the script still runs and leaves metadata columns empty.
metadataXlsx = fullfile(scriptDir,'Table_SURE.xlsx');

% Events to process:
%   []                         -> process ALL events in the shapefile
%   [20161030]                 -> process a single event
%   [19791015, 19920628, ...]  -> process a custom list of events
eventIDs = [];

% Shapefile attribute fields:
%   eventField          : field identifying each earthquake (numeric or text)
%   principalClassField : field identifying principal-fault traces (set to ''
%                         to use all polylines in the shapefile)
%   principalClassValue : target value for principal traces (e.g., 1 in SURE)
eventField          = 'IdE';
principalClassField = 'Comp_rank';
principalClassValue = 1;

% Coordinate system of the input shapefile:
%   'auto'       -> automatically detect geographic (deg) vs projected (m)
%   'geographic' -> Longitude/Latitude in degrees (converted to local meters)
%   'projected'  -> already in planar metric coordinates (meters)
inputCoordinateSystem = 'auto';

% -------------------------------------------------------------------------
% 2. OUTPUT & EXECUTION SETTINGS
% -------------------------------------------------------------------------

% Output directory (created automatically if it does not exist).
outDir = fullfile(scriptDir,'BSR_RESULTS');

% Parallel processing for candidate endpoint-pair searches:
% Automatically caps workers to available local cores and falls back to
% serial execution if the Parallel Computing Toolbox is not installed.
useParallelEndpointPairs = true;
parallelWorkers          = 4;

% Diagnostic figures:
% Number of top-ranked candidate maps saved per event (0 = none, Inf = all).
numberCandidateFigures = 3;

% Save separate comparison figures when multiple off-trace travel-time
% multipliers are evaluated (automatically enabled if >1 multiplier is set).
saveTravelTimeScenarioFigures = false;

% -------------------------------------------------------------------------
% 3. GEOMETRY CLEANING & GRAPH CONSTRUCTION
% -------------------------------------------------------------------------

% Remove consecutive duplicate vertices closer than this tolerance (m).
% This is the only operation allowed to modify observed vertex sequences.
duplicateVertexTolerance_m  = 0.05;

% Discard degenerate polyline parts shorter than this length (m).
minimumCleanFeatureLength_m = 1.0;

% Cluster graph nodes only when they are effectively coincident (m).
nodeSnapTolerance_m         = 1.0;

% Dynamic junctions: project a trace tip onto the interior of a nearby trace
% if their separation is <= junctionTolerance_m and the projection is at
% least minimumSplitDistance_m away from both ends of the receiving trace.
junctionTolerance_m         = 300;
minimumSplitDistance_m      = 25;
splitMergeTolerance_m       = 5;

% Adaptive Douglas-Peucker tolerance (m) for identifying significant exit
% vertices along observed traces: eps_DP = max(min, min(max, frac * L)).
minimumSimplificationTolerance_m = 50;
maximumSimplificationTolerance_m = 500;
simplificationLengthFraction     = 0.002;

% Selective adaptive TRACE-to-TRACE attachments:
% Allows internal exits to attach to the nearest point on a different trace
% within adaptiveTraceAttachmentRadius_m. Automatically skipped on
% exceptionally fragmented graphs to keep memory and runtime bounded.
useAdaptiveTraceAttachments             = true;
adaptiveTraceAttachmentRadius_m         = 1000;
adaptiveTraceAttachmentsPerNode         = 1;
warnSignificantExitNodes                = 1000;
disableAdaptiveAboveSignificantExitNodes = 3000;
disableAdaptiveAboveEstimatedConnections = 250000;
adaptiveTraceNearEndpointOffset_m       = 0;
adaptiveCloseAnchorOffset_m             = 10;

% -------------------------------------------------------------------------
% 4. ARTIFICIAL GAPS, ROUTING & SELECTION CRITERIA
% -------------------------------------------------------------------------

% Maximum Euclidean length (m) allowed for a single artificial connection.
maxGap_m = 15000;

% Sensitivity mode: if true, repeats the full reconstruction across all
% values in maxGapValues_m and writes results into gap_* subfolders.
runMaxGapSensitivity = false;
if runMaxGapSensitivity
    maxGapValues_m = [15000 10000 5000 2000 1000 500];
else
    maxGapValues_m = maxGap_m;
end

% Artificial gap connection mode:
%   'significantToSignificantAndTerminal' (default) : connects significant
%       exit nodes to other significant exits or original feature tips.
%   'significantToTerminal' : connects significant exits only to original tips.
%   'terminalToAll'         : at least one endpoint must be terminal.
%   'terminalOnly'          : both endpoints must be terminal.
%   'all'                   : all node pairs within maxGap_m (slower).
gapConnectionMode         = 'significantToSignificantAndTerminal';
maximumConnectionsPerExit = 50;
minimumArtificialGap_m    = 1.0 * nodeSnapTolerance_m;

% Maximum allowed direction change (degrees) between consecutive graph edges.
maximumAllowedTurn_deg    = 140;

% Off-trace travel-time penalty multiplier(s) (v_trace = 1, v_gap = 1/K).
offTraceTimeMultipliers   = 5;

% Progressive extreme-tip search levels along the principal rupture axis.
extremeTipsPerSideLevels         = [10 20 30 50];
maxCandidatePairs                = Inf;
minimumGlobalExtentForCompletion = 0.98;

% Lexicographic ranking tolerances:
globalExtentTolerance = 0.005;
coverageTolerance     = 0.005;
nGapTolerance         = 0;
maxGapTolerance_m     = 1.0;
totalGapTolerance_m   = 1.0;
meanTurnTolerance     = 0.1;
backtrackTolerance    = 1e-4;
pathCostTolerance     = 1e-6;

% Final continuity tolerances:
assemblyContinuityTolerance_m   = 1.0;
gapTraceIntersectionTolerance_m = max(1.0,nodeSnapTolerance_m);

% -------------------------------------------------------------------------
% 5. CONSERVATIVE TOPOLOGICAL FALLBACKS (FOR FRAGMENTED NETWORKS)
% -------------------------------------------------------------------------

% Pre-merge mutually nearest, collinear trace fragments before building the
% graph when an event exceeds fragmentedTracePremergeMinParts.
useFragmentedTracePremerge             = true;
fragmentedTracePremergeMinParts        = 1000;
fragmentedTracePremergeDistance_m      = 10;
fragmentedTracePremergeMaximumTurn_deg = 30;
useSyntheticObservedBoundaryExits      = true;

% If standard search finds zero valid paths and endpoints are disconnected,
% add minimal conservative bridges across disconnected components.
useConnectivityFallback              = true;
useUniqueFallbackTraceLinks          = true;
fallbackUniqueMergeDistance_m        = 10;
fallbackUniqueMaximumMergeTurn_deg   = 30;

% -------------------------------------------------------------------------
% OPTIONAL PROGRAMMATIC OVERRIDES
% -------------------------------------------------------------------------
% External batch runners can define a struct 'BSR_EXTERNAL_OVERRIDE' in the
% workspace before calling this script to override eventIDs, maxGap_m, or outDir.
if exist('BSR_EXTERNAL_OVERRIDE','var') && isstruct(BSR_EXTERNAL_OVERRIDE)
    if isfield(BSR_EXTERNAL_OVERRIDE,'eventIDs') && ...
            ~isempty(BSR_EXTERNAL_OVERRIDE.eventIDs)
        eventIDs = BSR_EXTERNAL_OVERRIDE.eventIDs;
    end
    if isfield(BSR_EXTERNAL_OVERRIDE,'maxGap_m') && ...
            ~isempty(BSR_EXTERNAL_OVERRIDE.maxGap_m)
        maxGap_m = BSR_EXTERNAL_OVERRIDE.maxGap_m;
        if ~runMaxGapSensitivity
            maxGapValues_m = maxGap_m;
        end
    end
    if isfield(BSR_EXTERNAL_OVERRIDE,'outDir') && ...
            ~isempty(BSR_EXTERNAL_OVERRIDE.outDir)
        outDir = BSR_EXTERNAL_OVERRIDE.outDir;
    end
end

%% =========================================================================
%  PREPARATION & INPUT VALIDATION
% =========================================================================

if ~isfile(ruptureShp)
    error(['Input shapefile not found:\n  %s\n' ...
           'Please update ''ruptureShp'' in USER SETTINGS to point to ' ...
           'your fault-trace shapefile.'],ruptureShp);
end

if ~exist(outDir,'dir')
    mkdir(outDir);
end

travelTimeScenarios = repmat(struct( ...
    'traceSpeed',1.0, ...
    'offTraceSpeed',NaN, ...
    'offTraceMultiplier',NaN),numel(offTraceTimeMultipliers),1);

for iScenario = 1:numel(offTraceTimeMultipliers)
    travelTimeScenarios(iScenario).traceSpeed = 1.0;
    travelTimeScenarios(iScenario).offTraceMultiplier = ...
        offTraceTimeMultipliers(iScenario);
    travelTimeScenarios(iScenario).offTraceSpeed = ...
        1 / offTraceTimeMultipliers(iScenario);
end

if numel(offTraceTimeMultipliers) > 1
    saveTravelTimeScenarioFigures = true;
end

fprintf('Reading %s ...\n',ruptureShp);
Rall = shaperead(ruptureShp);

if isempty(Rall)
    error('Input shapefile is empty: %s',ruptureShp);
end

idAll = getFlexibleField(Rall,eventField);

if isempty(principalClassField)
    principalMask = true(numel(Rall),1);
    fprintf('Principal-fault filter: none | using all %d input features\n', ...
        numel(Rall));
else
    principalValues = getFlexibleField(Rall,principalClassField);
    principalMask = matchFieldValue(principalValues,principalClassValue);

    fprintf('Principal-fault filter: %s = %s | %d of %d input features selected\n', ...
        principalClassField,string(principalClassValue), ...
        sum(principalMask),numel(Rall));
end

if ~any(principalMask)
    error(['No principal-fault features were selected. Check ', ...
           '''principalClassField'' and ''principalClassValue''.']);
end

eventInfo = readEventMetadata(metadataXlsx);

if isempty(eventIDs)
    selectedIDs = idAll(principalMask);
    if isnumeric(selectedIDs)
        selectedIDs = selectedIDs(isfinite(selectedIDs));
        eventIDs = unique(selectedIDs,'stable');
    else
        selectedIDs = string(selectedIDs);
        selectedIDs = selectedIDs(~ismissing(selectedIDs) & strlength(selectedIDs)>0);
        eventIDs = unique(selectedIDs,'stable');
    end
else
    eventIDs = eventIDs(:);
end

fprintf('Events to process: %d\n',numel(eventIDs));

baseOutDir = outDir;
sensitivityMode = numel(maxGapValues_m) > 1;

%% =========================================================================
%  MAXIMUM-GAP LOOP / EVENT LOOP
% =========================================================================

for iMaxGapScenario = 1:numel(maxGapValues_m)

    maxGap_m = maxGapValues_m(iMaxGapScenario);
    if sensitivityMode
        outDir = fullfile(baseOutDir, ...
            sprintf('gap_%05dm',round(maxGap_m)));
    else
        outDir = baseOutDir;
    end
    if ~exist(outDir,'dir')
        mkdir(outDir);
    end

    fprintf('\n============================================================\n');
    fprintf('MAXIMUM-GAP SCENARIO %d/%d: %.1f km\n', ...
        iMaxGapScenario,numel(maxGapValues_m),maxGap_m/1000);
    fprintf('Output directory: %s\n',outDir);
    fprintf('============================================================\n');

    summaryRows = {};
    qualityRows = {};

    for ie = 1:numel(eventIDs)

        eventID = eventIDs(ie);
        eventTag = formatEventTag(eventID);

        fprintf('\n[%d/%d] Event %s\n',ie,numel(eventIDs),eventTag);

        eventMask = matchFieldValue(idAll,eventID);
        idx = eventMask & principalMask;
        PFraw = Rall(idx);

        if isempty(PFraw)
            [summaryRows,qualityRows] = appendInvalidInputRows( ...
                summaryRows,qualityRows,eventID,eventInfo,"NO_PRINCIPAL_FEATURES");
            warning('Event %s: no principal-fault features.',eventTag);
            continue;
        end

        %% ----------------------------------------------------------------
        % Extract original polyline parts and convert to local metric XY.
        % -----------------------------------------------------------------

        original = extractPolylineParts(PFraw);

        if isempty(original)
            [summaryRows,qualityRows] = appendInvalidInputRows( ...
                summaryRows,qualityRows,eventID,eventInfo,"NO_VALID_GEOMETRY");
            warning('Event %s: no valid geometry.',eventTag);
            continue;
        end

        allLon = vertcat(original.lon);
        allLat = vertcat(original.lat);

        lon0 = mean(allLon,'omitnan');
        lat0 = mean(allLat,'omitnan');

        isGeographic = determineCoordinateSystem( ...
            inputCoordinateSystem,allLon,allLat);

        for i = 1:numel(original)
            if isGeographic
                [original(i).x,original(i).y] = lonlat2local( ...
                    original(i).lon,original(i).lat,lon0,lat0);
            else
                original(i).x = original(i).lon;
                original(i).y = original(i).lat;
            end

            original(i).cum_m = polylineCumulativeDistance( ...
                original(i).x,original(i).y);

            original(i).length_m = original(i).cum_m(end);
            original(i).startXY  = [original(i).x(1),original(i).y(1)];
            original(i).endXY    = [original(i).x(end),original(i).y(end)];
        end

        valid = [original.length_m] > 0;
        original = original(valid);

        if isempty(original)
            [summaryRows,qualityRows] = appendInvalidInputRows( ...
                summaryRows,qualityRows,eventID,eventInfo,"ALL_PARTS_DEGENERATE");
            warning('Event %s: all rank-1 parts are degenerate.',eventTag);
            continue;
        end

        nPartsBeforePreprocessing = numel(original);

        [original,preprocessingStats] = cleanObservedRank1Geometry( ...
            original, ...
            duplicateVertexTolerance_m, ...
            minimumCleanFeatureLength_m);

        if isempty(original)
            [summaryRows,qualityRows] = appendInvalidInputRows( ...
                summaryRows,qualityRows,eventID,eventInfo,"EMPTY_AFTER_CLEANING");
            warning('Event %s: preprocessing removed all rank-1 parts.',eventTag);
            continue;
        end

        nPartsAfterCleaning = numel(original);

        % Retain the cleaned source features for provenance and trace-usage
        % auditing. Source intervals are preserved even if pre-merge runs.
        for i = 1:numel(original)
            original(i).observedLength_m = original(i).length_m;
            original(i).SourcePartIntervals = [i,0,original(i).length_m];
            original(i).MergeConnectorIntervals = zeros(0,2);
        end
        originalBeforeFragmentMerge = original;

        fragmentedMergeStats = emptyFragmentedTraceMergeStats();
        if useFragmentedTracePremerge && ...
                numel(original) >= fragmentedTracePremergeMinParts
            warning('BSR:FragmentedTracePremerge', ...
                ['Event %s has %d cleaned rank-1 parts. Applying geometric ', ...
                 'TRACE pre-merge before graph construction.'], ...
                eventTag,numel(original));
            [original,fragmentedMergeStats] = mergeFragmentedTraceParts( ...
                original,fragmentedTracePremergeDistance_m, ...
                fragmentedTracePremergeMaximumTurn_deg);
            fprintf(['  Fragmented TRACE pre-merge: %d -> %d parts ', ...
                     '(%d compatible merges, distance <= %.1f m, turn <= %.1f deg)\n'], ...
                fragmentedMergeStats.PartsBefore, ...
                fragmentedMergeStats.PartsAfter, ...
                fragmentedMergeStats.MergedPairs, ...
                fragmentedTracePremergeDistance_m, ...
                fragmentedTracePremergeMaximumTurn_deg);
        end

        for i = 1:numel(original)
            if ~isfield(original,'observedLength_m') || ...
                    ~isfinite(original(i).observedLength_m)
                original(i).observedLength_m = original(i).length_m;
            end
        end
        totalObservedLength_m = sum([original.observedLength_m]);

        fprintf('  Original rank-1 parts: %d\n',nPartsBeforePreprocessing);
        fprintf('  Cleaned immutable rank-1 parts: %d\n',nPartsAfterCleaning);
        fprintf('  Removed duplicate vertices: %d\n', ...
            preprocessingStats.RemovedVertices);
        fprintf('  Merged feature pairs: %d\n', ...
            fragmentedMergeStats.MergedPairs);
        fprintf('  Total observed rank-1 length: %.2f km\n', ...
            totalObservedLength_m/1000);

        %% ----------------------------------------------------------------
        % Build dynamic split positions from tip-to-feature projections.
        % -----------------------------------------------------------------

        [splitPositions,junctionRecords] = findDynamicJunctions( ...
            original, ...
            junctionTolerance_m, ...
            minimumSplitDistance_m, ...
            splitMergeTolerance_m);

        fprintf('  Dynamic interior junctions: %d\n', ...
            height(junctionRecords));

        % Add Douglas-Peucker vertices as internal split positions (valid
        % early-exit nodes along observed polylines).
        [splitPositions,significantVertexRecords] = ...
            addDouglasPeuckerSplitPositions( ...
                original,splitPositions,splitMergeTolerance_m, ...
                minimumSimplificationTolerance_m, ...
                maximumSimplificationTolerance_m, ...
                simplificationLengthFraction);

        fprintf('  Douglas-Peucker significant vertices: %d\n', ...
            height(significantVertexRecords));

        %% ----------------------------------------------------------------
        % Split each feature at all split positions while preserving shape.
        % -----------------------------------------------------------------

        traceEdgesRaw = splitOriginalFeatures( ...
            original,splitPositions,splitMergeTolerance_m);

        fprintf('  Trace subsegments after splitting: %d\n', ...
            numel(traceEdgesRaw));

        %% ----------------------------------------------------------------
        % Build and snap graph nodes.
        % -----------------------------------------------------------------

        [nodes,traceEdges] = buildSnappedTraceGraph( ...
            traceEdgesRaw,nodeSnapTolerance_m,original);

        nodes.IsSignificantExit = identifySignificantExitNodes( ...
            nodes,significantVertexRecords,nodeSnapTolerance_m);

        % Optional: treat boundaries between synthetic pre-merge segments and
        % observed TRACE segments as additional exit/attachment locations.
        if useSyntheticObservedBoundaryExits
            nodes.IsSignificantExit = nodes.IsSignificantExit | ...
                identifySyntheticObservedBoundaryNodes(nodes,traceEdges);
        end

        % Dynamic junction projections are valid attachment/exit nodes.
        nodes.IsSignificantExit = nodes.IsSignificantExit | ...
            identifyDynamicJunctionNodes( ...
                nodes,junctionRecords,nodeSnapTolerance_m);

        % Original tips are also valid exit nodes.
        nodes.IsSignificantExit = ...
            nodes.IsSignificantExit | nodes.IsOriginalTip;
        nodes.IsAdaptiveAttachment = false(height(nodes),1);

        traceDegree = accumarray( ...
            [traceEdges.Node1;traceEdges.Node2], ...
            1, ...
            [height(nodes),1]);

        nodes.TraceDegree = traceDegree;
        nodes.IsTerminal = traceDegree == 1;
        nodes.IsJunction = traceDegree >= 3;

        fprintf('  Graph nodes: %d\n',height(nodes));
        fprintf('  Terminal nodes: %d\n',sum(nodes.IsTerminal));
        fprintf('  Branch/junction nodes: %d\n',sum(nodes.IsJunction));
        fprintf('  Significant exit nodes: %d\n',sum(nodes.IsSignificantExit));

        % Complexity safeguard evaluated before adaptive attachments.
        nGraphNodesBeforeAdaptive = height(nodes);
        nSignificantExitNodes = nnz(nodes.IsSignificantExit);
        nTerminalNodesBeforeAdaptive = nnz(nodes.IsTerminal);
        significantExitFraction = nSignificantExitNodes / max(nGraphNodesBeforeAdaptive,1);
        estimatedGapConnectionsBeforeAdaptive = ...
            nSignificantExitNodes * maximumConnectionsPerExit;

        adaptiveAttachmentsRequested = useAdaptiveTraceAttachments && ...
            adaptiveTraceAttachmentsPerNode > 0 && ...
            adaptiveTraceAttachmentRadius_m > 0;
        adaptiveAttachmentsEnabled = adaptiveAttachmentsRequested;
        adaptiveAttachmentsSkipReason = "NONE";

        if nSignificantExitNodes >= warnSignificantExitNodes || ...
                estimatedGapConnectionsBeforeAdaptive >= ...
                    disableAdaptiveAboveEstimatedConnections
            warning('BSR:HighlyFragmentedNetwork', ...
                ['Event %s has a highly fragmented graph: %d graph nodes, ', ...
                 '%d significant exits (%.2f%%), %d terminal nodes.'], ...
                eventTag,nGraphNodesBeforeAdaptive,nSignificantExitNodes, ...
                100*significantExitFraction,nTerminalNodesBeforeAdaptive);
        end

        if adaptiveAttachmentsRequested
            skipReasons = strings(0,1);
            if nSignificantExitNodes > disableAdaptiveAboveSignificantExitNodes
                skipReasons(end+1) = "SIGNIFICANT_EXIT_LIMIT"; %#ok<AGROW>
            end
            if estimatedGapConnectionsBeforeAdaptive > ...
                    disableAdaptiveAboveEstimatedConnections
                skipReasons(end+1) = "ESTIMATED_CONNECTION_LIMIT"; %#ok<AGROW>
            end

            if ~isempty(skipReasons)
                adaptiveAttachmentsEnabled = false;
                adaptiveAttachmentsSkipReason = join(skipReasons,";");
                fprintf(['  Adaptive TRACE attachments disabled automatically: ', ...
                         '%s\n'],adaptiveAttachmentsSkipReason);
            end
        elseif ~useAdaptiveTraceAttachments
            adaptiveAttachmentsSkipReason = "USER_DISABLED";
        elseif adaptiveTraceAttachmentsPerNode <= 0 || ...
                adaptiveTraceAttachmentRadius_m <= 0
            adaptiveAttachmentsSkipReason = "ZERO_ATTACHMENT_SETTING";
        end

        fprintf(['  Adaptive attachment policy: requested=%d, enabled=%d, ', ...
                 'estimated gap connections=%d\n'], ...
            adaptiveAttachmentsRequested,adaptiveAttachmentsEnabled, ...
            estimatedGapConnectionsBeforeAdaptive);

        %% ----------------------------------------------------------------
        % Add selective adaptive TRACE-to-TRACE attachment nodes.
        % -----------------------------------------------------------------

        if adaptiveAttachmentsEnabled
            [nodes,traceEdges,adaptiveTraceEdges,adaptiveTraceStats] = ...
                addAdaptiveTraceAttachments( ...
                    nodes,traceEdges,adaptiveTraceAttachmentRadius_m, ...
                    minimumArtificialGap_m,adaptiveTraceAttachmentsPerNode, ...
                    nodeSnapTolerance_m,adaptiveTraceNearEndpointOffset_m, ...
                    adaptiveCloseAnchorOffset_m);
        else
            [nodes,traceEdges,adaptiveTraceEdges,adaptiveTraceStats] = ...
                addAdaptiveTraceAttachments( ...
                    nodes,traceEdges,adaptiveTraceAttachmentRadius_m, ...
                    minimumArtificialGap_m,0, ...
                    nodeSnapTolerance_m,adaptiveTraceNearEndpointOffset_m, ...
                    adaptiveCloseAnchorOffset_m);
        end

        fprintf(['  Adaptive TRACE attachments: %d nodes, %d connectors ', ...
                 '(radius %.1f m; enabled=%d)\n'], ...
            adaptiveTraceStats.NodesAdded,adaptiveTraceStats.ConnectorsAdded, ...
            adaptiveTraceAttachmentRadius_m,adaptiveAttachmentsEnabled);

        %% ----------------------------------------------------------------
        % Add explicit tip-to-feature junction connectors.
        % -----------------------------------------------------------------

        junctionEdges = buildJunctionConnectorEdges( ...
            nodes,junctionRecords,nodeSnapTolerance_m);

        junctionEdges = concatenateEdgeTables(junctionEdges,adaptiveTraceEdges);

        fprintf('  Junction connector edges: %d\n',height(junctionEdges));

        %% ----------------------------------------------------------------
        % Add artificial gap edges.
        % -----------------------------------------------------------------

        existingEdges = concatenateEdgeTables(traceEdges,junctionEdges);

        graphDegree = accumarray( ...
            [existingEdges.Node1;existingEdges.Node2], ...
            1, ...
            [height(nodes),1]);

        nodes.GraphDegree = graphDegree;
        nodes.IsTerminal = graphDegree == 1;
        nodes.IsJunction = graphDegree >= 3;

        gapEdges = buildArtificialGapEdges( ...
            nodes, ...
            existingEdges, ...
            maxGap_m, ...
            minimumArtificialGap_m, ...
            gapConnectionMode, ...
            maximumConnectionsPerExit);

        allEdges = concatenateEdgeTables(existingEdges,gapEdges);

        traceDegree = accumarray( ...
            [traceEdges.Node1;traceEdges.Node2], ...
            1,[height(nodes),1]);
        nodes.TraceDegree = traceDegree;
        graphDegree = accumarray( ...
            [allEdges.Node1;allEdges.Node2], ...
            1,[height(nodes),1]);
        nodes.GraphDegree = graphDegree;
        nodes.IsTerminal = graphDegree == 1;
        nodes.IsJunction = graphDegree >= 3;

        fprintf('  Artificial gap edges available: %d\n',height(gapEdges));

        % Build the directional transition state graph once per event.
        fprintf('  Preparing reusable directional graph ...\n');
        tGraph = tic;
        stateCache = prepareBSRStateGraph(nodes,allEdges,maximumAllowedTurn_deg);
        fprintf('  Directional graph ready: %d states, %d transitions (%.1f s)\n', ...
            stateCache.nStates,numedges(stateCache.baseGraph),toc(tGraph));

        %% ----------------------------------------------------------------
        % Global endpoint span along the principal rupture axis (PCA).
        % -----------------------------------------------------------------

        [globalOrigin,globalAxis,globalNodeProgress,globalObservedExtent_m] = ...
            computeGlobalEndpointProgress(original,nodes); %#ok<ASGLU>

        %% ----------------------------------------------------------------
        % Determine candidate start/end nodes from original feature tips.
        % -----------------------------------------------------------------

        tipNodes = identifyOriginalTipNodes( ...
            original,nodes,nodeSnapTolerance_m);
        tipNodesAll = tipNodes;

        physicalGraph = graph(allEdges.Node1,allEdges.Node2,[],height(nodes));
        physicalCompID = conncomp(physicalGraph);
        physicalCompID = physicalCompID(:);
        nPhysicalComponents = max(physicalCompID);
        physicalComponentSizes = accumarray(physicalCompID,1, ...
            [nPhysicalComponents 1]);
        fprintf('  Physical components: %d | largest: %d / %d nodes\n', ...
            nPhysicalComponents,max(physicalComponentSizes),height(nodes));

        parallelEndpointPairsActive = false;
        if useParallelEndpointPairs
            try
                if license('test','Distrib_Computing_Toolbox')
                    pool = gcp('nocreate');
                    if isempty(pool)
                        cluster = parcluster('local');
                        nWorkersToStart = min(parallelWorkers,cluster.NumWorkers);
                        if nWorkersToStart >= 2
                            parpool('local',nWorkersToStart);
                            pool = gcp('nocreate');
                        end
                    end
                    parallelEndpointPairsActive = ~isempty(pool);
                    if parallelEndpointPairsActive
                        fprintf('  Parallel endpoint search: %d worker(s)\n', ...
                            pool.NumWorkers);
                    end
                end
            catch parallelError
                warning('BSR:ParallelFallback', ...
                    'Parallel search unavailable; using serial mode: %s', ...
                    parallelError.message);
                parallelEndpointPairsActive = false;
            end
        end

        % Fallback bookkeeping (remains 0 for standard events).
        fallbackUsed = false;
        fallbackAttempted = false;
        fallbackEdgesAdded = 0;
        componentsBeforeFallback = nPhysicalComponents;
        fallbackBridgeAudit = table();

        directionRelaxedFallbackAttempted = false;
        directionRelaxedFallbackUsed = false;
        directionRelaxedMaximumTurn_deg = 180;

        % At most two endpoint-search passes: standard graph first, then
        % topological or direction-relaxed fallback only if required.
        while true

            candidateTemplate = emptyCandidate();
            candidates = repmat(candidateTemplate,0,1);
            nCand = 0;
            searchedPairs = zeros(0,2);
            globalPairCounter = 0;
            completePathFound = false;

            for iLevel = 1:numel(extremeTipsPerSideLevels)

                nExtremeTipsPerSide = extremeTipsPerSideLevels(iLevel);

                [candidateTips,candidatePairs,startSideTips,endSideTips] = ...
                    chooseOppositeExtremeTipPairs( ...
                        tipNodes, ...
                        globalNodeProgress, ...
                        nExtremeTipsPerSide, ...
                        maxCandidatePairs);

                pairMatrix = sort([candidatePairs.StartNode candidatePairs.EndNode],2);
                if ~isempty(searchedPairs)
                    isNewPair = ~ismember(pairMatrix,searchedPairs,'rows');
                    candidatePairs = candidatePairs(isNewPair,:);
                    pairMatrix = pairMatrix(isNewPair,:);
                end

                allPairMatrixThisLevel = pairMatrix;

                fprintf(['  Endpoint-search level %d per side: ', ...
                         '%d start-side tips, %d end-side tips, %d new pairs\n'], ...
                    nExtremeTipsPerSide, ...
                    height(startSideTips), ...
                    height(endSideTips), ...
                    height(candidatePairs));

                fprintf('    candidate endpoint nodes represented: %d\n', ...
                    height(candidateTips));

                nReachThisLevel = nnz( ...
                    physicalCompID(candidatePairs.StartNode) == ...
                    physicalCompID(candidatePairs.EndNode));
                fprintf('    physically connected endpoint pairs: %d / %d\n', ...
                    nReachThisLevel,height(candidatePairs));

                searchedPairs = unique([searchedPairs;allPairMatrixThisLevel], ...
                    'rows','stable');
                isPhysicallyConnected = physicalCompID(candidatePairs.StartNode) == ...
                    physicalCompID(candidatePairs.EndNode);
                candidatePairs = candidatePairs(isPhysicallyConnected,:);

                if isempty(candidatePairs)
                    fprintf('    no physically connected pairs; Dijkstra skipped\n');
                    continue;
                end

                levelCandidateStart = nCand + 1;

                nPairsThisLevel = height(candidatePairs);
                pairIndices = globalPairCounter + (1:nPairsThisLevel)';
                pairResults = cell(nPairsThisLevel,1);

                if parallelEndpointPairsActive
                    parfor ipair = 1:nPairsThisLevel
                        pairResults{ipair} = solveEndpointPairCandidateSet( ...
                            nodes,allEdges, ...
                            candidatePairs.StartNode(ipair), ...
                            candidatePairs.EndNode(ipair), ...
                            pairIndices(ipair),physicalCompID, ...
                            travelTimeScenarios,stateCache, ...
                            totalObservedLength_m, ...
                            assemblyContinuityTolerance_m,globalNodeProgress, ...
                            globalObservedExtent_m,minimumGlobalExtentForCompletion, ...
                            candidateTemplate);
                    end
                    fprintf('    Parallel Dijkstra completed: %d/%d pairs\n', ...
                        nPairsThisLevel,nPairsThisLevel);
                else
                    for ipair = 1:nPairsThisLevel
                        if ipair == 1 || mod(ipair,10) == 0
                            fprintf('    Dijkstra pair %d/%d\n', ...
                                ipair,nPairsThisLevel);
                        end
                        pairResults{ipair} = solveEndpointPairCandidateSet( ...
                            nodes,allEdges, ...
                            candidatePairs.StartNode(ipair), ...
                            candidatePairs.EndNode(ipair), ...
                            pairIndices(ipair),physicalCompID, ...
                            travelTimeScenarios,stateCache, ...
                            totalObservedLength_m, ...
                            assemblyContinuityTolerance_m,globalNodeProgress, ...
                            globalObservedExtent_m,minimumGlobalExtentForCompletion, ...
                            candidateTemplate);
                    end
                end

                globalPairCounter = globalPairCounter + nPairsThisLevel;

                for ipair = 1:nPairsThisLevel
                    pairCandidates = pairResults{ipair};
                    for ialt = 1:numel(pairCandidates)
                        nCand = nCand + 1;
                        candidates(nCand,1) = pairCandidates(ialt);
                    end
                end

                if nCand >= levelCandidateStart
                    levelCandidates = candidates(levelCandidateStart:nCand);
                    maxExtentLevel = max([levelCandidates.GlobalExtentCoverage]);
                    completePathFound = any( ...
                        [levelCandidates.ReachesGlobalEndpoints]);

                    fprintf('    valid paths: %d | maximum extent: %.2f %%', ...
                        numel(levelCandidates),100*maxExtentLevel);

                    if completePathFound
                        fprintf(' | complete path found\n');
                    else
                        fprintf(' | expanding extreme-tip search\n');
                    end
                else
                    fprintf('    valid paths: 0 | expanding extreme-tip search\n');
                end

                if completePathFound
                    break;
                end
            end

            fprintf('  Endpoint pairs evaluated in total: %d\n', ...
                size(searchedPairs,1));

            if isempty(searchedPairs)
                nPhysicallyReachableNow = 0;
            else
                nPhysicallyReachableNow = nnz( ...
                    physicalCompID(searchedPairs(:,1)) == ...
                    physicalCompID(searchedPairs(:,2)));
            end

            % Topological connectivity fallback (only if 0 candidates and 0
            % physically connected endpoint pairs across >1 components).
            if useConnectivityFallback && ~fallbackAttempted && ...
                    isempty(candidates) && nPhysicalComponents > 1 && ...
                    nPhysicallyReachableNow == 0 && ~isempty(searchedPairs)
                fallbackAttempted = true;
                fprintf(['  FALLBACK: no candidate and 0 physically connected ', ...
                         'endpoint pairs across %d components.\n'], ...
                    nPhysicalComponents);

                uniqueFallbackEdges = table();
                uniqueFallbackAudit = table();
                if useUniqueFallbackTraceLinks
                    [uniqueFallbackEdges,uniqueFallbackAudit] = ...
                        buildUniqueFallbackTraceBridges( ...
                            nodes,existingEdges,original,physicalCompID, ...
                            nodeSnapTolerance_m,fallbackUniqueMergeDistance_m, ...
                            fallbackUniqueMaximumMergeTurn_deg);
                    fprintf(['  FALLBACK unique close-trace links: %d ', ...
                             '(distance <= %.1f m, turn <= %.1f deg)\n'], ...
                        height(uniqueFallbackEdges), ...
                        fallbackUniqueMergeDistance_m, ...
                        fallbackUniqueMaximumMergeTurn_deg);
                end

                if ~isempty(uniqueFallbackEdges)
                    gapEdges = concatenateEdgeTables(gapEdges,uniqueFallbackEdges);
                    allEdges = concatenateEdgeTables(existingEdges,gapEdges);
                    physicalGraph = graph(allEdges.Node1,allEdges.Node2,[],height(nodes));
                    physicalCompID = conncomp(physicalGraph);
                    physicalCompID = physicalCompID(:);
                    nPhysicalComponents = max(physicalCompID);
                    physicalComponentSizes = accumarray(physicalCompID,1, ...
                        [nPhysicalComponents 1]);
                    fprintf('  FALLBACK after unique links: %d physical component(s) remain.\n', ...
                        nPhysicalComponents);
                end

                extraGapEdges = table();
                minimalFallbackAudit = table();
                if nPhysicalComponents > 1
                    [extraGapEdges,minimalFallbackAudit] = ...
                        buildMinimalIntercomponentBridges( ...
                            nodes,allEdges,physicalCompID, ...
                            maxGap_m,minimumArtificialGap_m,gapConnectionMode);
                end

                if ~isempty(uniqueFallbackEdges) || ~isempty(extraGapEdges)
                    nUniqueFallbackEdges = height(uniqueFallbackEdges);
                    nMinimalFallbackEdges = height(extraGapEdges);
                    fallbackEdgesAdded = nUniqueFallbackEdges + nMinimalFallbackEdges;

                    if nMinimalFallbackEdges > 0
                        gapEdges = concatenateEdgeTables(gapEdges,extraGapEdges);
                    end

                    fallbackBaseID = height(existingEdges) + ...
                        height(gapEdges) - fallbackEdgesAdded;

                    if ~isempty(uniqueFallbackAudit)
                        uniqueFallbackAudit.EdgeID = ...
                            fallbackBaseID + (1:nUniqueFallbackEdges)';
                        uniqueFallbackAudit.BridgeType = ...
                            repmat("UNIQUE_CLOSE_TRACE",nUniqueFallbackEdges,1);
                    end
                    if ~isempty(minimalFallbackAudit)
                        minimalFallbackAudit.EdgeID = ...
                            fallbackBaseID + nUniqueFallbackEdges + ...
                            (1:nMinimalFallbackEdges)';
                        minimalFallbackAudit.BridgeType = ...
                            repmat("MINIMAL_COMPONENT",nMinimalFallbackEdges,1);
                        minimalFallbackAudit.Distance_m = ...
                            minimalFallbackAudit.Length_m;
                        minimalFallbackAudit.Turn_deg = nan(nMinimalFallbackEdges,1);
                        minimalFallbackAudit.PartA = nan(nMinimalFallbackEdges,1);
                        minimalFallbackAudit.PartB = nan(nMinimalFallbackEdges,1);
                        minimalFallbackAudit.IdS_A = nan(nMinimalFallbackEdges,1);
                        minimalFallbackAudit.IdS_B = nan(nMinimalFallbackEdges,1);
                    end
                    auditNames = {'SourceComponent','TargetComponent', ...
                        'Node1','Node2','Length_m','Distance_m','Turn_deg', ...
                        'PartA','PartB','IdS_A','IdS_B','EdgeID','BridgeType'};
                    if ~isempty(uniqueFallbackAudit)
                        uniqueFallbackAudit = uniqueFallbackAudit(:,auditNames);
                    end
                    if ~isempty(minimalFallbackAudit)
                        minimalFallbackAudit = minimalFallbackAudit(:,auditNames);
                    end
                    if isempty(uniqueFallbackAudit)
                        fallbackBridgeAudit = minimalFallbackAudit;
                    elseif isempty(minimalFallbackAudit)
                        fallbackBridgeAudit = uniqueFallbackAudit;
                    else
                        fallbackBridgeAudit = [uniqueFallbackAudit;minimalFallbackAudit];
                    end

                    allEdges = concatenateEdgeTables(existingEdges,gapEdges);

                    clear stateCache
                    fprintf('  Rebuilding directional graph after %d bridges ...\n', ...
                        fallbackEdgesAdded);
                    tFallbackGraph = tic;
                    stateCache = prepareBSRStateGraph( ...
                        nodes,allEdges,maximumAllowedTurn_deg);
                    fprintf('  New graph: %d states, %d transitions (%.1f s)\n', ...
                        stateCache.nStates, ...
                        numedges(stateCache.baseGraph),toc(tFallbackGraph));
                    physicalGraph = graph(allEdges.Node1,allEdges.Node2,[],height(nodes));
                    physicalCompID = conncomp(physicalGraph);
                    physicalCompID = physicalCompID(:);
                    nPhysicalComponents = max(physicalCompID);
                    physicalComponentSizes = accumarray(physicalCompID,1, ...
                        [nPhysicalComponents 1]);
                    fallbackUsed = true;
                    fprintf('  FALLBACK: components %d -> %d; added %d gaps.\n', ...
                        componentsBeforeFallback,nPhysicalComponents, ...
                        fallbackEdgesAdded);
                    continue;
                else
                    fprintf(['  FALLBACK: no admissible inter-component bridge ', ...
                             'within maxGap = %.0f m.\n'],maxGap_m);
                end
            end

            % Direction-relaxed recovery when endpoints are physically
            % connected in a single dominant component spanning the rupture,
            % but strict turn limits block all paths.
            if isempty(candidates) && ~directionRelaxedFallbackAttempted && ...
                    nPhysicallyReachableNow > 0 && ~isempty(searchedPairs)

                componentProgressMin = accumarray( ...
                    physicalCompID,globalNodeProgress, ...
                    [nPhysicalComponents 1],@min,NaN);
                componentProgressMax = accumarray( ...
                    physicalCompID,globalNodeProgress, ...
                    [nPhysicalComponents 1],@max,NaN);
                componentExtentFraction = ...
                    (componentProgressMax - componentProgressMin) ./ ...
                    max(globalObservedExtent_m,eps);

                [dominantExtentFraction,dominantComponentID] = ...
                    max(componentExtentFraction);
                dominantTipMask = physicalCompID(tipNodes.NodeID) == ...
                    dominantComponentID;
                dominantTips = tipNodes(dominantTipMask,:);

                if dominantExtentFraction >= minimumGlobalExtentForCompletion && ...
                        height(dominantTips) >= 2
                    directionRelaxedFallbackAttempted = true;
                    directionRelaxedFallbackUsed = true;
                    tipNodes = dominantTips;

                    fprintf(['  DIRECTION-RELAXED FALLBACK: no valid ', ...
                        'direction-constrained path, but component %d spans ', ...
                        '%.2f %% of the global extent.\n'], ...
                        dominantComponentID,100*dominantExtentFraction);
                    fprintf(['  DIRECTION-RELAXED FALLBACK: restricting endpoint ', ...
                        'search to %d tips in the dominant component and ', ...
                        'allowing turns up to %.1f deg.\n'], ...
                        height(dominantTips),directionRelaxedMaximumTurn_deg);

                    clear stateCache
                    tRelaxedGraph = tic;
                    stateCache = prepareBSRStateGraph( ...
                        nodes,allEdges,directionRelaxedMaximumTurn_deg);
                    fprintf(['  Direction-relaxed graph ready: %d states, ', ...
                        '%d transitions (%.1f s)\n'], ...
                        stateCache.nStates,numedges(stateCache.baseGraph), ...
                        toc(tRelaxedGraph));
                    continue;
                else
                    directionRelaxedFallbackAttempted = true;
                    fprintf(['  DIRECTION-RELAXED FALLBACK skipped: dominant ', ...
                        'component spans %.2f %% of the global extent and has ', ...
                        '%d eligible tips.\n'], ...
                        100*dominantExtentFraction,height(dominantTips));
                end
            end

            break;
        end % end of connectivity recovery loop

        %% ----------------------------------------------------------------
        % Handle events where no valid BSR path could be constructed.
        % -----------------------------------------------------------------

        if isempty(candidates)
            physicalComponents = physicalCompID;
            if isempty(searchedPairs)
                nPhysicallyReachable = 0;
                nEndpointPairs = 0;
            else
                nPhysicallyReachable = nnz( ...
                    physicalComponents(searchedPairs(:,1)) == ...
                    physicalComponents(searchedPairs(:,2)));
                nEndpointPairs = size(searchedPairs,1);
            end
            fprintf(['  No-path diagnostic: %d/%d endpoint pairs share ', ...
                     'a physical connected component.\n'], ...
                nPhysicallyReachable,nEndpointPairs);
            failureDir = fullfile(outDir,sprintf('IdE_%s',eventTag));
            if ~exist(failureDir,'dir'), mkdir(failureDir); end
            if fallbackUsed
                writetable(fallbackBridgeAudit,fullfile(failureDir, ...
                    sprintf('BSR_fallback_bridges_IdE_%s.csv',eventTag)));
            end

            compCount = nPhysicalComponents;
            ComponentID = (1:compCount)';
            NodeCount = physicalComponentSizes;
            traceMaskForAudit = allEdges.EdgeType=="TRACE";
            traceCompIDs = physicalComponents( ...
                allEdges.Node1(traceMaskForAudit));
            ObservedTraceLength_m = accumarray( ...
                traceCompIDs,allEdges.Length_m(traceMaskForAudit), ...
                [compCount 1],@sum,0);
            TraceEdgeCount = accumarray( ...
                traceCompIDs,1,[compCount 1],@sum,0);
            TipCount = accumarray(physicalComponents(tipNodesAll.NodeID),1, ...
                [compCount 1],@sum,0);
            ProgressMin_m = accumarray( ...
                physicalComponents,globalNodeProgress, ...
                [compCount 1],@min,NaN);
            ProgressMax_m = accumarray( ...
                physicalComponents,globalNodeProgress, ...
                [compCount 1],@max,NaN);
            ProgressSpan_m = ProgressMax_m - ProgressMin_m;
            ExtentFraction = ProgressSpan_m / max(globalObservedExtent_m,eps);
            componentAudit = table(ComponentID,NodeCount,TraceEdgeCount, ...
                TipCount,ObservedTraceLength_m,ProgressMin_m, ...
                ProgressMax_m,ProgressSpan_m,ExtentFraction);
            componentAudit = sortrows( ...
                componentAudit,'ObservedTraceLength_m','descend');
            componentAuditFile = fullfile(failureDir, ...
                sprintf('BSR_components_IdE_%s.csv',eventTag));
            writetable(componentAudit,componentAuditFile);

            if ~isempty(searchedPairs)
                StartNode = searchedPairs(:,1);
                EndNode = searchedPairs(:,2);
                StartComponent = physicalComponents(StartNode);
                EndComponent = physicalComponents(EndNode);
                PhysicallyConnected = StartComponent == EndComponent;
                pairAudit = table(StartNode,EndNode,StartComponent, ...
                    EndComponent,PhysicallyConnected);
                writetable(pairAudit,fullfile(failureDir, ...
                    sprintf('BSR_endpoint_pair_connectivity_IdE_%s.csv',eventTag)));
            end

            fprintf('  Top components by observed TRACE length:\n');
            for ic = 1:min(5,height(componentAudit))
                fprintf(['    component %d: nodes=%d, tips=%d, ', ...
                         'TRACE=%.2f km, global span=%.1f%%\n'], ...
                    componentAudit.ComponentID(ic), ...
                    componentAudit.NodeCount(ic), ...
                    componentAudit.TipCount(ic), ...
                    componentAudit.ObservedTraceLength_m(ic)/1000, ...
                    100*componentAudit.ExtentFraction(ic));
            end
            fprintf('  Connectivity tables written to %s\n',failureDir);

            diagnosticPath = fullfile(failureDir, ...
                sprintf('BSR_no_valid_path_IdE_%s.txt',eventTag));
            fdiag = fopen(diagnosticPath,'w');
            if fdiag >= 0
                fprintf(fdiag,'IdE=%s\nGraphNodes=%d\n',eventTag,height(nodes));
                fprintf(fdiag,'TraceEdges=%d\nJunctionEdges=%d\nGapEdges=%d\n', ...
                    height(traceEdges),height(junctionEdges),height(gapEdges));
                fprintf(fdiag,'DirectionalStates=%d\nDirectionalTransitions=%d\n', ...
                    stateCache.nStates,numedges(stateCache.baseGraph));
                fprintf(fdiag,'EndpointPairsEvaluated=%d\n',nEndpointPairs);
                fprintf(fdiag,'PhysicalComponents=%d\n',nPhysicalComponents);
                fprintf(fdiag,'ComponentsBeforeFallback=%d\n',componentsBeforeFallback);
                fprintf(fdiag,'FallbackAttempted=%d\n',fallbackAttempted);
                fprintf(fdiag,'FallbackUsed=%d\n',fallbackUsed);
                fprintf(fdiag,'FallbackEdgesAdded=%d\n',fallbackEdgesAdded);
                fprintf(fdiag,'DirectionRelaxedFallbackAttempted=%d\n', ...
                    directionRelaxedFallbackAttempted);
                fprintf(fdiag,'DirectionRelaxedFallbackUsed=%d\n', ...
                    directionRelaxedFallbackUsed);
                fprintf(fdiag,'EndpointPairsPhysicallyConnected=%d\n', ...
                    nPhysicallyReachable);
                fprintf(fdiag,['IMPORTANT: Physical connectivity is necessary ', ...
                    'but not sufficient for a valid direction-constrained BSR.\n']);
                fclose(fdiag);
            end
            % Record NO_PATH event in global summary and quality tables so
            % multi-threshold runs account for 100% of requested events.
            infoRow = eventInfo(string(eventInfo.IdE) == string(eventID),:);
            mwNoPath = NaN;
            kinNoPath = "";
            nameNoPath = "";
            if ~isempty(infoRow)
                mwNoPath = infoRow.Mw(1);
                kinNoPath = infoRow.Kinematics(1);
                nameNoPath = infoRow.Name(1);
            end

            noPathFailureModes = buildFailureModesFlags( ...
                "NO_PATH",NaN,NaN,NaN,NaN,NaN, ...
                double(fallbackUsed),0,NaN,"NO_PATH","NOT_EVALUATED",NaN);

            summaryRows(end+1,:) = { ...
                eventID,nameNoPath,mwNoPath,kinNoPath, ...
                numel(original),height(traceEdges),height(nodes), ...
                height(junctionRecords),totalObservedLength_m, ...
                nSignificantExitNodes,significantExitFraction, ...
                adaptiveAttachmentsRequested,adaptiveAttachmentsEnabled, ...
                adaptiveAttachmentsSkipReason, ...
                adaptiveTraceStats.NodesAdded,adaptiveTraceStats.ConnectorsAdded, ...
                estimatedGapConnectionsBeforeAdaptive, ...
                NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN, ...
                NaN,NaN,NaN,NaN,NaN,NaN,NaN,false,NaN, ...
                "NOT_EVALUATED","NOT_EVALUATED","NO_PATH", ...
                "NOT_EVALUATED",noPathFailureModes,"NO_PATH", ...
                NaN,NaN,NaN, ...
                fallbackUsed,fallbackEdgesAdded, ...
                directionRelaxedFallbackUsed, ...
                componentsBeforeFallback,nPhysicalComponents, ...
                0,0, ...
                NaN,NaN,NaN,NaN,NaN,NaN, ...
                NaN,NaN,NaN,NaN,NaN,NaN,NaN, ...
                NaN,NaN,NaN,NaN, ...
                0,0,0,0,0, ...
                "NO_PATH",0,0,0,NaN,"",NaN,NaN,NaN,NaN,0}; %#ok<AGROW>

            qualityRows(end+1,:) = { ...
                eventID,string(eventID),nameNoPath, ...
                "NOT_EVALUATED","NO_PATH","NOT_EVALUATED", ...
                noPathFailureModes,NaN,NaN, ...
                NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN, ...
                NaN,NaN,NaN,NaN,NaN,NaN, ...
                double(fallbackUsed),0,NaN,"NO_PATH", ...
                "NO_PATH",0,0,0,NaN,NaN,"", ...
                NaN,NaN,NaN,NaN,0, ...
                0,0,0,0,0,"FRACTION_ON_TRACE_ONLY"}; %#ok<AGROW>

            warning('Event %s: no valid dynamic path found.',eventTag);
            continue;
        end

        %% ----------------------------------------------------------------
        % Candidate ranking, selection, and post-selection normalization.
        % -----------------------------------------------------------------

        candidates = removeDuplicateDynamicCandidates(candidates);

        [candidates,paretoSummary] = annotateParetoCandidates( ...
            candidates,minimumGlobalExtentForCompletion);

        selectionSettings = struct( ...
            'minimumGlobalExtentForCompletion', ...
                minimumGlobalExtentForCompletion, ...
            'globalExtentTolerance',globalExtentTolerance, ...
            'coverageTolerance',coverageTolerance, ...
            'nGapTolerance',nGapTolerance, ...
            'maxGapTolerance_m',maxGapTolerance_m, ...
            'totalGapTolerance_m',totalGapTolerance_m, ...
            'meanTurnTolerance',meanTurnTolerance, ...
            'backtrackTolerance',backtrackTolerance, ...
            'pathCostTolerance',pathCostTolerance);

        [selectedIndex,selectionLog,candidates] = ...
            selectCandidateLexicographically(candidates,selectionSettings);

        best = candidates(selectedIndex);
        selectedBeforeExport = best;

        selectionLog = selectionLog(:);
        selectionLog(end+1,1) = string(sprintf( ...
            'Artificial connections count GAP + JUNCTION longer than %.3f m.', ...
            assemblyContinuityTolerance_m));
        selectionLog(end+1,1) = string(sprintf( ...
            ['Pareto diagnostic: %d complete candidates, %d ', ...
             'Pareto-optimal candidates.'], ...
            paretoSummary.NCompleteCandidates, ...
            paretoSummary.NParetoOptimal));
        if fallbackUsed
            selectionLog(end+1,1) = string(sprintf( ...
                ['Connectivity fallback used: %d added inter-component GAP ', ...
                 'edges, original components %d, final components %d.'], ...
                fallbackEdgesAdded,componentsBeforeFallback,nPhysicalComponents));
        end
        if directionRelaxedFallbackUsed
            selectionLog(end+1,1) = string(sprintf( ...
                ['Direction-relaxed fallback used: endpoint search was ', ...
                 'restricted to the dominant physical component and the ', ...
                 'turn limit was relaxed to %.1f deg.'], ...
                directionRelaxedMaximumTurn_deg));
        end

        % Convert finite JUNCTION edges (> continuity tolerance) into explicit
        % GAP edges in the final exported BSR.
        [allEdges,best.DirectedEdgeStates,nConvertedJunctions] = ...
            convertSelectedJunctionsToGaps( ...
                allEdges,best.DirectedEdgeStates, ...
                assemblyContinuityTolerance_m);

        % Insert explicit GAP edges wherever consecutive selected edges are
        % separated by more than assemblyContinuityTolerance_m.
        [allEdges,best.DirectedEdgeStates,nInsertedAssemblyGaps] = ...
            insertMissingAssemblyGaps( ...
                nodes,allEdges,best.DirectedEdgeStates, ...
                assemblyContinuityTolerance_m);

        if nConvertedJunctions > 0 || nInsertedAssemblyGaps > 0
            best = evaluateDynamicCandidate( ...
                best,nodes,allEdges,totalObservedLength_m, ...
                assemblyContinuityTolerance_m);

            beforeFields = {'FiniteJunctionCount','FiniteJunctionLength_m'};
            for ib = 1:numel(beforeFields)
                f = beforeFields{ib};
                best.(f) = selectedBeforeExport.(f);
            end
            candidates(selectedIndex) = best;

            if nConvertedJunctions > 0
                fprintf(['  Final output converted %d dynamic junction(s) ', ...
                    'to artificial connection(s).\n'],nConvertedJunctions);
            end

            if nInsertedAssemblyGaps > 0
                fprintf('  Final continuity check inserted %d artificial connection(s).\n', ...
                    nInsertedAssemblyGaps);
            end
        end

        % Consistency checks between ranking metrics and final edge geometry.
        chosenEdgeIDs = best.DirectedEdgeStates(:,1);
        outputGapMask = allEdges.EdgeType(chosenEdgeIDs) == "GAP";
        outputGapLengths = allEdges.Length_m(chosenEdgeIDs(outputGapMask));

        if best.NumberArtificialGaps ~= sum(outputGapMask) || ...
                abs(best.TotalGap_m - sum(outputGapLengths)) > ...
                max(1e-5,1e-9*max(1,best.TotalGap_m))
            error('BSR:FinalGapMismatch', ...
                'Final GAP metrics disagree with selected exported edge geometry.');
        end
        if nInsertedAssemblyGaps == 0 && ...
                (best.NumberArtificialGaps ~= ...
                 selectedBeforeExport.NumberArtificialGaps || ...
                 abs(best.TotalGap_m - selectedBeforeExport.TotalGap_m) > ...
                 max(1e-5,1e-9*max(1,best.TotalGap_m)))
            error('BSR:NormalizedGapMismatch', ...
                ['Candidate-ranking connection metrics differ from final ', ...
                 'output although no assembly gap was inserted.']);
        end
        if nInsertedAssemblyGaps > 0
            warning('BSR:AssemblyConnections', ...
                ['Event %s required %d post-ranking assembly GAP(s). ', ...
                 'Review final continuity and ranking consistency manually.'], ...
                eventTag,nInsertedAssemblyGaps);
        end

        if directionRelaxedFallbackUsed
            warning('BSR:DirectionRelaxedFallback', ...
                ['Event %s was reconstructed with the direction-relaxed ', ...
                 'dominant-component fallback. Review the resulting turn ', ...
                 'and GAP metrics.'],eventTag);
        end

        fprintf('  Selected BSR:\n');
        fprintf('    global extent: %.2f %%\n',100*best.GlobalExtentCoverage);
        fprintf('    reaches global endpoints: %d\n',best.ReachesGlobalEndpoints);
        fprintf('    trace coverage: %.2f %%\n',100*best.Coverage);
        fprintf('    trace edges: %d\n',best.NumberTraceEdges);
        fprintf('    artificial gaps: %d\n',best.NumberArtificialGaps);
        fprintf('    maximum gap: %.1f m\n',best.MaximumGap_m);
        fprintf('    total gap: %.1f m\n',best.TotalGap_m);
        fprintf('    mean turn: %.1f deg\n',best.MeanTurn_deg);
        fprintf('    backtracking: %.5f\n',best.BacktrackingFraction);

        %% ----------------------------------------------------------------
        % Assemble final BSR geometry and run audits.
        % -----------------------------------------------------------------

        BSR = assembleDynamicBSR( ...
            nodes,allEdges,best.DirectedEdgeStates,lon0,lat0,isGeographic);

        traceUsageAudit = buildTraceUsageAudit( ...
            originalBeforeFragmentMerge,original,allEdges, ...
            best.DirectedEdgeStates, ...
            gapTraceIntersectionTolerance_m,nodeSnapTolerance_m);

        fractionOnRank1 = BSR.TraceLength_m / max(BSR.LengthWithGaps_m,eps);

        balanceTolerance_m = max(0.01,1e-7*max(1,BSR.GraphPathLength_m));
        lengthBalancePass = ...
            abs(BSR.LengthBalanceResidual_m) <= balanceTolerance_m && ...
            abs(BSR.TraceLengthBalanceResidual_m) <= balanceTolerance_m;
        fprintf(['  Length accounting: graph=%.3f m, exported=%.3f m, ', ...
                 'implicit joins=%d (%.3f m), residual=%.6f m\n'], ...
            BSR.GraphPathLength_m,BSR.LengthWithGaps_m, ...
            BSR.ImplicitJoinCount,BSR.ImplicitJoinLength_m, ...
            BSR.LengthBalanceResidual_m);
        if ~lengthBalancePass
            warning('BSR:LengthBalance', ...
                ['Event %s: graph/exported-length balance or TRACE-length ', ...
                 'balance exceeds %.4f m. Inspect geometric joins and geometry.'], ...
                eventTag,balanceTolerance_m);
        end

        if best.GlobalExtentCoverage >= minimumGlobalExtentForCompletion || ...
                best.ReachesGlobalEndpoints
            reconstructionStatus = "COMPLETE";
        else
            reconstructionStatus = "PARTIAL";
        end

        observationalSupportClass = assignObservationalSupportClass( ...
            fractionOnRank1,reconstructionStatus);

        if best.Coverage < 0.50
            geometryFlag = "LOW_TRACE_COVERAGE";
        else
            geometryFlag = "OK";
        end

        gapIntersectionAudit = auditGapTraceIntersections( ...
            allEdges,best.DirectedEdgeStates,gapTraceIntersectionTolerance_m);

        uniquenessDiag = assessCandidateUniquenessInMemory( ...
            candidates,allEdges,best.CandidateID, ...
            minimumGlobalExtentForCompletion);

        fallbackEdgesUsedInBSR = 0;
        fallbackLengthUsedInBSR_m = 0;
        if fallbackUsed
            selectedFallbackMask = ismember( ...
                best.DirectedEdgeStates(:,1),fallbackBridgeAudit.EdgeID);
            fallbackEdgesUsedInBSR = nnz(selectedFallbackMask);
            fallbackLengthUsedInBSR_m = sum(allEdges.Length_m( ...
                best.DirectedEdgeStates(selectedFallbackMask,1)));
            fprintf('  FALLBACK bridges actually used by BSR: %d / %d (%.1f m)\n', ...
                fallbackEdgesUsedInBSR,fallbackEdgesAdded, ...
                fallbackLengthUsedInBSR_m);
        end

        failureModes = buildFailureModesFlags( ...
            reconstructionStatus,fractionOnRank1, ...
            best.GlobalExtentCoverage,best.Coverage, ...
            best.MaximumGap_m,best.BacktrackingFraction, ...
            double(fallbackUsed),fallbackEdgesUsedInBSR, ...
            double(lengthBalancePass),geometryFlag, ...
            uniquenessDiag.CandidateUniqueness, ...
            gapIntersectionAudit.AnyGapCrossesMappedTrace);

        % Keep ReconstructionConfidence synchronized with ObservationalSupport_AD
        % for backward compatibility with downstream tools.
        reconstructionConfidence = observationalSupportClass;

        best.ObservationalSupport_AD  = observationalSupportClass;
        best.ReconstructionConfidence = reconstructionConfidence;
        best.ReconstructionStatus     = reconstructionStatus;
        best.CandidateUniqueness      = uniquenessDiag.CandidateUniqueness;
        best.FailureModes             = failureModes;
        best.GeometryFlag             = geometryFlag;
        best.FractionOnRank1          = fractionOnRank1;
        best.LengthDecomposition      = struct( ...
            'ObservedTraceLength_m',BSR.GraphTraceLength_m, ...
            'ExplicitGapLength_m',BSR.GraphExplicitGapLength_m, ...
            'SyntheticPremergeTraceLength_m',BSR.GraphSyntheticTraceLength_m, ...
            'ResidualJunctionLength_m',BSR.GraphResidualJunctionLength_m, ...
            'ImplicitJoinLength_m',BSR.ImplicitJoinLength_m, ...
            'ExportedInferredLength_m',BSR.ExportedInferredLength_m, ...
            'ExportedPolylineLength_m',BSR.LengthWithGaps_m);

        fprintf(['  Diagnostics: support=%s (TRACE=%.2f%%) | status=%s | ', ...
                 'uniqueness=%s (pool=%d, distinct=%d) | flags=%s\n'], ...
            observationalSupportClass,100*fractionOnRank1, ...
            reconstructionStatus,uniquenessDiag.CandidateUniqueness, ...
            uniquenessDiag.NCompetitiveCandidates, ...
            uniquenessDiag.NDistinctCompetitivePaths,failureModes);



        %% ----------------------------------------------------------------
        % Export event tables, figures, and MAT archive.
        % -----------------------------------------------------------------

        eventDir = fullfile(outDir,sprintf('IdE_%s',eventTag));
        if ~exist(eventDir,'dir')
            mkdir(eventDir);
        end

        if fallbackUsed
            writetable(fallbackBridgeAudit,fullfile(eventDir, ...
                sprintf('BSR_fallback_bridges_IdE_%s.csv',eventTag)));
        end

        traceUsageAudit.IdE = repmat(eventID,height(traceUsageAudit),1);
        traceUsageAudit = movevars(traceUsageAudit,'IdE','Before',1);
        writetable(traceUsageAudit,fullfile(eventDir, ...
            sprintf('BSR_trace_usage_audit_IdE_%s.csv',eventTag)));

        fprintf(['  BSR-TRACE audit: %d NOTUSED, %d PARTIALLY_USED, ', ...
                 '%d COMPLETELY_USED, %d INTERSECT\n'], ...
            nnz(traceUsageAudit.UsageClass=="NOTUSED"), ...
            nnz(traceUsageAudit.UsageClass=="PARTIALLY_USED"), ...
            nnz(traceUsageAudit.UsageClass=="COMPLETELY_USED"), ...
            nnz(traceUsageAudit.UsageClass=="INTERSECT"));

        nTraceAuditNotUsed = nnz(traceUsageAudit.UsageClass=="NOTUSED");
        nTraceAuditPartiallyUsed = nnz(traceUsageAudit.UsageClass=="PARTIALLY_USED");
        nTraceAuditCompletelyUsed = nnz(traceUsageAudit.UsageClass=="COMPLETELY_USED");
        nTraceAuditIntersect = nnz(traceUsageAudit.UsageClass=="INTERSECT");

        % Vertex table
        nV = numel(BSR.X);
        BSRTable = table( ...
            repmat(eventID,nV,1), ...
            (1:nV)', ...
            BSR.X(:),BSR.Y(:), ...
            BSR.Lon(:),BSR.Lat(:), ...
            BSR.CumDistanceUsed_m(:), ...
            BSR.XoverL(:), ...
            BSR.CumDistanceTraceOnly_m(:), ...
            BSR.XoverL_TraceOnly(:), ...
            BSR.EdgeID(:), ...
            BSR.EdgeType(:), ...
            BSR.OriginalPartIndex(:), ...
            BSR.IdS(:), ...
            BSR.IsObservedTrace(:), ...
            BSR.IsImplicitJoinVertex(:), ...
            BSR.ImplicitJoinAtVertex_m(:), ...
            'VariableNames',{ ...
            'IdE','VertexID','X_m','Y_m','Longitude','Latitude', ...
            'AlongBSRDistance_m','XoverL', ...
            'AlongTraceDistance_m','XoverL_TraceOnly', ...
            'EdgeID','EdgeType','OriginalPartIndex','IdS','IsObservedTrace', ...
            'IsImplicitJoinVertex','ImplicitJoinAtVertex_m'});

        writetable(BSRTable,fullfile( ...
            eventDir,sprintf('BSR_IdE_%s.csv',eventTag)));

        % Length and implicit-join audit tables
        writetable(BSR.ImplicitJoinTable,fullfile(eventDir, ...
            sprintf('BSR_implicit_joins_IdE_%s.csv',eventTag)));

        LengthAudit = table( ...
            eventID,BSR.GraphPathLength_m,BSR.GraphTraceLength_m, ...
            BSR.GraphExplicitGapLength_m,BSR.GraphSyntheticTraceLength_m, ...
            BSR.GraphResidualJunctionLength_m, ...
            BSR.GraphNonTraceLength_m,BSR.LengthWithGaps_m, ...
            BSR.TraceLength_m,BSR.ExportedInferredLength_m, ...
            BSR.ImplicitJoinCount,BSR.ImplicitJoinLength_m, ...
            BSR.MaximumImplicitJoin_m,BSR.LengthBalanceResidual_m, ...
            BSR.TraceLengthBalanceResidual_m, ...
            balanceTolerance_m,lengthBalancePass, ...
            'VariableNames',{'IdE','GraphPathLength_m', ...
            'GraphTraceLength_m','ExplicitGapLength_m', ...
            'SyntheticPremergeTraceLength_m','ResidualJunctionLength_m', ...
            'GraphNonTraceLength_m', ...
            'ExportedPolylineLength_m','ExportedTraceLength_m', ...
            'ExportedInferredLength_m','ImplicitJoinCount', ...
            'ImplicitJoinLength_m','MaximumImplicitJoin_m', ...
            'LengthBalanceResidual_m','TraceLengthBalanceResidual_m', ...
            'BalanceTolerance_m','LengthBalancePass'});
        writetable(LengthAudit,fullfile(eventDir, ...
            sprintf('BSR_length_audit_IdE_%s.csv',eventTag)));

        % Selected edge table
        SelectedEdgeTable = buildSelectedEdgeTable(eventID,best,allEdges);
        writetable(SelectedEdgeTable,fullfile( ...
            eventDir,sprintf('BSR_edges_IdE_%s.csv',eventTag)));

        % Graph nodes and all-edges tables
        nodesOut = nodes;
        if isGeographic
            [nodesOut.Longitude,nodesOut.Latitude] = local2lonlat( ...
                nodesOut.X_m,nodesOut.Y_m,lon0,lat0);
        else
            nodesOut.Longitude = nan(height(nodesOut),1);
            nodesOut.Latitude  = nan(height(nodesOut),1);
        end
        nodesOut.IdE = repmat(eventID,height(nodesOut),1);
        nodesOut = movevars(nodesOut,'IdE','Before',1);

        writetable(nodesOut,fullfile( ...
            eventDir,sprintf('BSR_nodes_IdE_%s.csv',eventTag)));

        allEdgesOut = removevars(allEdges,{'XGeom','YGeom'});
        allEdgesOut.IdE = repmat(eventID,height(allEdgesOut),1);
        allEdgesOut = movevars(allEdgesOut,'IdE','Before',1);

        writetable(allEdgesOut,fullfile( ...
            eventDir,sprintf('BSR_all_edges_IdE_%s.csv',eventTag)));

        % Candidate table and selection log
        CandidateTable = candidatesToDynamicTable(candidates,eventID);
        writetable(CandidateTable,fullfile( ...
            eventDir,sprintf('BSR_candidates_IdE_%s.csv',eventTag)));

        writeSelectionExplanation( ...
            fullfile(eventDir,sprintf('BSR_selection_IdE_%s.txt',eventTag)), ...
            eventTag,best,selectionLog);

        % Diagnostic figures (gray layer uses pre-merge observed traces)
        makeBSRDiagnosticFigure( ...
            originalBeforeFragmentMerge,nodes,allEdges,best,eventTag,eventDir);

        if saveTravelTimeScenarioFigures
            makeTravelTimeScenarioFigures( ...
                originalBeforeFragmentMerge,nodes,allEdges,candidates, ...
                travelTimeScenarios,eventTag,eventDir, ...
                lon0,lat0,isGeographic,selectionSettings);
        end

        if numberCandidateFigures > 0
            makeDynamicCandidateFigures( ...
                originalBeforeFragmentMerge,nodes,allEdges,candidates,eventTag,eventDir, ...
                numberCandidateFigures);
        end

        % Workspace archive
        save(fullfile(eventDir,sprintf('BSR_IdE_%s.mat',eventTag)), ...
            'BSR','best','candidates','selectionLog', ...
            'selectedBeforeExport', ...
            'original','nodes','traceEdges','junctionEdges','gapEdges','allEdges', ...
            'originalBeforeFragmentMerge','fragmentedMergeStats', ...
            'junctionRecords','significantVertexRecords','candidateTips','candidatePairs', ...
            'fallbackUsed','fallbackAttempted','fallbackEdgesAdded', ...
            'directionRelaxedFallbackAttempted', ...
            'directionRelaxedFallbackUsed', ...
            'directionRelaxedMaximumTurn_deg', ...
            'componentsBeforeFallback','nPhysicalComponents','fallbackBridgeAudit', ...
            'fallbackEdgesUsedInBSR','fallbackLengthUsedInBSR_m', ...
            'traceUsageAudit', ...
            'nGraphNodesBeforeAdaptive','nSignificantExitNodes', ...
            'nTerminalNodesBeforeAdaptive','significantExitFraction', ...
            'estimatedGapConnectionsBeforeAdaptive', ...
            'adaptiveAttachmentsRequested','adaptiveAttachmentsEnabled', ...
            'adaptiveAttachmentsSkipReason','adaptiveTraceStats', ...
            'paretoSummary', ...
            'observationalSupportClass','reconstructionStatus', ...
            'uniquenessDiag','gapIntersectionAudit','failureModes', ...
            'lon0','lat0','isGeographic');

        % Append global summary row
        infoRow = eventInfo(string(eventInfo.IdE) == string(eventID),:);
        mw = NaN;
        kin = "";
        eventName = "";
        if ~isempty(infoRow)
            mw = infoRow.Mw(1);
            kin = infoRow.Kinematics(1);
            eventName = infoRow.Name(1);
        end

        summaryRows(end+1,:) = { ...
            eventID,eventName,mw,kin, ...
            numel(original),height(traceEdges),height(nodes), ...
            height(junctionRecords),totalObservedLength_m, ...
            nSignificantExitNodes,significantExitFraction, ...
            adaptiveAttachmentsRequested,adaptiveAttachmentsEnabled, ...
            adaptiveAttachmentsSkipReason, ...
            adaptiveTraceStats.NodesAdded,adaptiveTraceStats.ConnectorsAdded, ...
            estimatedGapConnectionsBeforeAdaptive, ...
            best.Coverage,best.NumberTraceEdges,best.NumberJunctionEdges, ...
            best.NumberArtificialGaps,best.MaximumGap_m, ...
            best.MeanGap_m,best.TotalGap_m,best.MeanTurn_deg, ...
            best.BacktrackingFraction,best.StartNode,best.EndNode, ...
            best.WeightIndex,best.CandidateID,best.CandidateRank, ...
            BSR.TraceLength_m,BSR.LengthWithGaps_m, ...
            BSR.TotalLengthUsed_m,best.GlobalExtentCoverage, ...
            best.ReachesGlobalEndpoints,fractionOnRank1, ...
            observationalSupportClass,reconstructionConfidence, ...
            reconstructionStatus,uniquenessDiag.CandidateUniqueness, ...
            failureModes,geometryFlag, ...
            nConvertedJunctions,selectedBeforeExport.FiniteJunctionLength_m, ...
            nInsertedAssemblyGaps, ...
            fallbackUsed,fallbackEdgesAdded, ...
            directionRelaxedFallbackUsed, ...
            componentsBeforeFallback,nPhysicalComponents, ...
            fallbackEdgesUsedInBSR,fallbackLengthUsedInBSR_m, ...
            BSR.GraphPathLength_m,BSR.GraphTraceLength_m, ...
            BSR.GraphExplicitGapLength_m,BSR.GraphSyntheticTraceLength_m, ...
            BSR.GraphResidualJunctionLength_m,BSR.GraphNonTraceLength_m, ...
            BSR.ImplicitJoinCount,BSR.ImplicitJoinLength_m, ...
            BSR.MaximumImplicitJoin_m,BSR.LengthBalanceResidual_m, ...
            BSR.TraceLengthBalanceResidual_m, ...
            BSR.ExportedInferredLength_m,double(lengthBalancePass), ...
            nTraceAuditNotUsed, ...
            nTraceAuditPartiallyUsed, ...
            nTraceAuditCompletelyUsed, ...
            nTraceAuditIntersect, ...
            gapIntersectionAudit.NGapsChecked, ...
            gapIntersectionAudit.NGapsIntersectingMappedTrace, ...
            gapIntersectionAudit.NGapIntersections, ...
            gapIntersectionAudit.NGapNonEndpointIntersections, ...
            gapIntersectionAudit.AnyGapCrossesMappedTrace, ...
            uniquenessDiag.CandidateUniquenessBasis, ...
            uniquenessDiag.NPrimaryEquivalentCandidates, ...
            uniquenessDiag.NCompetitiveCandidates, ...
            uniquenessDiag.NDistinctCompetitivePaths, ...
            uniquenessDiag.SelectedCandidateRank, ...
            uniquenessDiag.CompetitiveCandidateRanks, ...
            uniquenessDiag.MaxHausdorffToSelected_m, ...
            uniquenessDiag.MinOverlapWithSelected, ...
            uniquenessDiag.MaxAbsoluteLengthDifference_m, ...
            uniquenessDiag.MaxAbsoluteLengthBias_percent, ...
            uniquenessDiag.NGeometriesCompared}; %#ok<AGROW>

        qualityRows(end+1,:) = { ...
            eventID,string(eventID),eventName, ...
            observationalSupportClass,reconstructionStatus, ...
            uniquenessDiag.CandidateUniqueness,failureModes, ...
            fractionOnRank1,1 - fractionOnRank1, ...
            BSR.GraphTraceLength_m,BSR.LengthWithGaps_m, ...
            BSR.ExportedInferredLength_m,BSR.GraphExplicitGapLength_m, ...
            BSR.GraphSyntheticTraceLength_m,BSR.GraphResidualJunctionLength_m, ...
            BSR.ImplicitJoinLength_m,BSR.GraphPathLength_m, ...
            best.GlobalExtentCoverage,best.Coverage, ...
            best.MaximumGap_m,best.NumberArtificialGaps,best.TotalGap_m, ...
            best.BacktrackingFraction,double(fallbackUsed), ...
            fallbackEdgesUsedInBSR,double(lengthBalancePass),geometryFlag, ...
            uniquenessDiag.CandidateUniquenessBasis, ...
            uniquenessDiag.NPrimaryEquivalentCandidates, ...
            uniquenessDiag.NCompetitiveCandidates, ...
            uniquenessDiag.NDistinctCompetitivePaths, ...
            best.CandidateID,uniquenessDiag.SelectedCandidateRank, ...
            uniquenessDiag.CompetitiveCandidateRanks, ...
            uniquenessDiag.MaxHausdorffToSelected_m, ...
            uniquenessDiag.MinOverlapWithSelected, ...
            uniquenessDiag.MaxAbsoluteLengthDifference_m, ...
            uniquenessDiag.MaxAbsoluteLengthBias_percent, ...
            uniquenessDiag.NGeometriesCompared, ...
            gapIntersectionAudit.NGapsChecked, ...
            gapIntersectionAudit.NGapsIntersectingMappedTrace, ...
            gapIntersectionAudit.NGapIntersections, ...
            gapIntersectionAudit.NGapNonEndpointIntersections, ...
            gapIntersectionAudit.AnyGapCrossesMappedTrace, ...
            "FRACTION_ON_TRACE_ONLY"}; %#ok<AGROW>
    end

    %% =====================================================================
    %  GLOBAL SUMMARY & QUALITY DIAGNOSTICS TABLES
    % =====================================================================

    if ~isempty(summaryRows)

        Summary = cell2table(summaryRows,'VariableNames',{ ...
            'IdE','Name','Mw','Kinematics', ...
            'NOriginalRank1Parts','NTraceSubsegments','NGraphNodes', ...
            'NDynamicJunctions','TotalObservedRank1Length_m', ...
            'NSignificantExitNodes','SignificantExitFraction', ...
            'AdaptiveAttachmentsRequested','AdaptiveAttachmentsEnabled', ...
            'AdaptiveAttachmentsSkipReason','NAdaptiveAttachmentNodes', ...
            'NAdaptiveAttachmentConnectors', ...
            'EstimatedGapConnectionsBeforeAdaptive', ...
            'Coverage','NTraceEdgesInBSR','NJunctionEdgesInBSR','NumberArtificialGaps', ...
            'MaximumGap_m','MeanGap_m','TotalGap_m','MeanTurn_deg', ...
            'BacktrackingFraction','StartNode','EndNode','TravelTimeScenario', ...
            'CandidateID','CandidateRank','BSR_TraceLength_m', ...
            'BSR_LengthWithGaps_m','BSR_LengthUsed_m', ...
            'GlobalExtentCoverage','ReachesGlobalEndpoints', ...
            'FractionOnRank1','ObservationalSupport_AD', ...
            'ReconstructionConfidence','ReconstructionStatus', ...
            'CandidateUniqueness','FailureModes','GeometryFlag', ...
            'NConvertedJunctions','ConvertedJunctionLength_m', ...
            'NInsertedAssemblyGaps', ...
            'FallbackUsed','FallbackEdgesAdded', ...
            'DirectionRelaxedFallbackUsed', ...
            'ComponentsBeforeFallback','ComponentsAfterFallback', ...
            'FallbackEdgesUsedInBSR','FallbackLengthUsedInBSR_m', ...
            'GraphPathLength_m','GraphTraceLength_m', ...
            'ExplicitGapLength_m','SyntheticPremergeTraceLength_m', ...
            'ResidualJunctionLength_m','GraphNonTraceLength_m', ...
            'ImplicitJoinCount','ImplicitJoinLength_m', ...
            'MaximumImplicitJoin_m','LengthBalanceResidual_m', ...
            'TraceLengthBalanceResidual_m','ExportedInferredLength_m', ...
            'LengthBalancePass','NTraceAuditNotUsed', ...
            'NTraceAuditPartiallyUsed','NTraceAuditCompletelyUsed', ...
            'NTraceAuditIntersect', ...
            'NGapsChecked','NGapsIntersectingMappedTrace', ...
            'NGapIntersections','NGapNonEndpointIntersections', ...
            'AnyGapCrossesMappedTrace', ...
            'CandidateUniquenessBasis','NPrimaryEquivalentCandidates', ...
            'NCompetitiveCandidates','NDistinctCompetitivePaths', ...
            'SelectedCandidateRank','CompetitiveCandidateRanks', ...
            'MaxHausdorffToSelected_m','MinOverlapWithSelected', ...
            'MaxAbsoluteLengthDifference_m','MaxAbsoluteLengthBias_percent', ...
            'NGeometriesCompared'});

        writetable(Summary,fullfile(outDir,'BSR_summary.csv'));

        QualityClasses = cell2table(qualityRows,'VariableNames',{ ...
            'IdE','IdE_text','Name', ...
            'ObservationalSupport_AD','ReconstructionStatus', ...
            'CandidateUniqueness','FailureModes','FractionOnTRACE', ...
            'FractionInferred', ...
            'GraphTraceLength_m','ExportedPolylineLength_m', ...
            'ExportedInferredLength_m','ExplicitGapLength_m', ...
            'SyntheticPremergeTraceLength_m','ResidualJunctionLength_m', ...
            'ImplicitJoinLength_m','GraphPathLength_m', ...
            'GlobalExtentCoverage','NetworkTraceCoverage', ...
            'MaximumGap_m','NumberArtificialGaps','TotalGap_m', ...
            'BacktrackingFraction','FallbackUsed','FallbackEdgesUsedInBSR', ...
            'LengthBalancePass','GeometryFlag','CandidateUniquenessBasis', ...
            'NPrimaryEquivalentCandidates','NCompetitiveCandidates', ...
            'NDistinctCompetitivePaths','SelectedCandidateID', ...
            'SelectedCandidateRank','CompetitiveCandidateRanks', ...
            'MaxHausdorffToSelected_m','MinOverlapWithSelected', ...
            'MaxAbsoluteLengthDifference_m','MaxAbsoluteLengthBias_percent', ...
            'NGeometriesCompared', ...
            'NGapsChecked','NGapsIntersectingMappedTrace', ...
            'NGapIntersections','NGapNonEndpointIntersections', ...
            'AnyGapCrossesMappedTrace','ClassBasis'});

        writetable(QualityClasses,fullfile(outDir,'BSR_quality_classes.csv'));

        % Write individual single-row summary CSVs when running in
        % multi-threshold sensitivity mode.
        if sensitivityMode
            for iSummaryRow = 1:height(Summary)
                eventSummary = Summary(iSummaryRow,:);
                rowTag = formatEventTag(eventSummary.IdE);
                writetable(eventSummary,fullfile(outDir, ...
                    sprintf('BSR_summary_IdE_%s.csv',rowTag)));
            end
        end
    end

    fprintf('Completed maximum-gap scenario %.1f km.\n',maxGap_m/1000);
end

fprintf('\nBSR processing completed.\n');

%% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================

function tag = formatEventTag(eventID)
%FORMATEVENTTAG Convert a numeric or string event ID into a safe filename tag.
    if isnumeric(eventID)
        if isfinite(eventID) && eventID == fix(eventID)
            tag = sprintf('%d',round(eventID));
        else
            tag = strrep(sprintf('%g',eventID),'.','p');
        end
    else
        tag = char(strtrim(string(eventID)));
        tag = regexprep(tag,'[^A-Za-z0-9_-]','_');
    end
end

function isGeo = determineCoordinateSystem(mode,lon,lat)
%DETERMINECOORDINATESYSTEM Identify geographic degrees vs planar meters.
    switch lower(strtrim(mode))
        case 'geographic'
            isGeo = true;
        case 'projected'
            isGeo = false;
        case 'auto'
            finiteMask = isfinite(lon) & isfinite(lat);
            if ~any(finiteMask)
                isGeo = true;
            else
                isGeo = all(abs(lon(finiteMask)) <= 180) && ...
                        all(abs(lat(finiteMask)) <= 90);
            end
        otherwise
            error('Unknown inputCoordinateSystem: %s (use ''auto'', ''geographic'', or ''projected'').',mode);
    end
end

function eventInfo = readEventMetadata(filename)
%READEVENTMETADATA Load optional earthquake metadata from Excel.
    eventInfo = table(strings(0,1),strings(0,1),zeros(0,1),strings(0,1), ...
        'VariableNames',{'IdE','Name','Mw','Kinematics'});

    if isempty(filename) || ~isfile(filename)
        fprintf('Event metadata file not found (%s); continuing without optional Mw/Name metadata.\n',filename);
        return;
    end

    T = readtable(filename,'VariableNamingRule','preserve');
    required = {'IdE','Name','Mw','Focal mechanism'};
    if ~all(ismember(required,T.Properties.VariableNames))
        warning('Metadata Excel %s lacks required columns (%s); skipping metadata.', ...
            filename,strjoin(required,', '));
        return;
    end

    ids = strtrim(string(T.('IdE')));
    names = strtrim(string(T.('Name')));
    mwRaw = T.('Mw');
    if isnumeric(mwRaw)
        mw = double(mwRaw);
    else
        mw = str2double(string(mwRaw));
    end
    fm = upper(strtrim(string(T.('Focal mechanism'))));
    kin = strings(height(T),1);
    kin(fm=="N")  = "Normal";
    kin(fm=="R")  = "Reverse";
    kin(fm=="SS") = "StrikeSlip";
    other = ~ismember(fm,["N","R","SS"]);
    kin(other) = fm(other);

    valid = ~ismissing(ids) & strlength(ids)>0 & ids~="NaN";
    eventInfo = table(ids(valid),names(valid),mw(valid),kin(valid), ...
        'VariableNames',{'IdE','Name','Mw','Kinematics'});
    [~,ia] = unique(eventInfo.IdE,'stable');
    if numel(ia) < height(eventInfo)
        warning('Duplicate IdE entries in metadata Excel; retaining first occurrence.');
        eventInfo = eventInfo(ia,:);
    end
    fprintf('Event metadata loaded: %d events from %s\n',height(eventInfo),filename);
end

function values = getFlexibleField(S,fieldName)
%GETFLEXIBLEFIELD Extract a numeric or text attribute column from a struct array.
    if ~isfield(S,fieldName)
        error('Input field "%s" was not found in the shapefile.',fieldName);
    end

    raw = {S.(fieldName)}';
    isNumericEntry = cellfun(@(v) isnumeric(v) && isscalar(v),raw);

    if all(isNumericEntry)
        values = cellfun(@double,raw);
    else
        values = strings(numel(raw),1);
        for i = 1:numel(raw)
            if ismissing(string(raw{i}))
                values(i) = missing;
            else
                values(i) = string(raw{i});
            end
        end
    end
end

function mask = matchFieldValue(values,targetValue)
%MATCHFIELDVALUE Match numeric or text attribute values safely.
    if isnumeric(values)
        if isnumeric(targetValue)
            target = double(targetValue);
        else
            target = str2double(string(targetValue));
        end

        if ~isfinite(target)
            error('Cannot compare numeric field with value "%s".',string(targetValue));
        end

        mask = isfinite(values) & abs(double(values) - target) < 1e-9;
        return;
    end

    valuesText = strtrim(string(values));
    targetText = strtrim(string(targetValue));
    mask = ~ismissing(valuesText) & strcmpi(valuesText,targetText);
end

function [features,stats] = cleanObservedRank1Geometry( ...
    features,duplicateTolerance,minimumLength)
%CLEANOBSERVEDRANK1GEOMETRY Remove consecutive duplicate vertices without
% moving endpoints, merging features, or simplifying observed shapes.
    stats = struct( ...
        'RemovedVertices',0, ...
        'SnappedTips',0, ...
        'MergedPairs',0);

    if isempty(features)
        return;
    end

    cleaned = repmat(features(1),0,1);

    for i = 1:numel(features)
        [x,y,nRemoved] = cleanPolylineVertices( ...
            features(i).x,features(i).y,duplicateTolerance);

        stats.RemovedVertices = stats.RemovedVertices + nRemoved;

        if numel(x) < 2
            continue;
        end

        if sum(hypot(diff(x),diff(y))) < minimumLength
            continue;
        end

        f = features(i);
        f.x = x;
        f.y = y;
        f = refreshFeatureGeometry(f);
        cleaned(end+1,1) = f; %#ok<AGROW>
    end

    features = cleaned;
end

function stats = emptyFragmentedTraceMergeStats()
    stats = struct( ...
        'PartsBefore',0, ...
        'PartsAfter',0, ...
        'MergedPairs',0, ...
        'MergedGroups',0, ...
        'EndpointLinks',0);
end

function [featuresOut,stats] = mergeFragmentedTraceParts( ...
    features,maxDistance,maxTurn)
%MERGEFRAGMENTEDTRACEPARTS Geometrically concatenate mutually nearest,
% compatible trace fragments in exceptionally fragmented networks while
% recording original source-part intervals for exact downstream auditing.

    stats = emptyFragmentedTraceMergeStats();
    stats.PartsBefore = numel(features);
    featuresOut = features;

    if numel(features) < 2 || maxDistance <= 0 || maxTurn < 0
        stats.PartsAfter = numel(features);
        return;
    end

    n = numel(features);
    nEndpoints = 2*n;
    partOfEndpoint = repelem((1:n)',2);
    sideOfEndpoint = repmat((1:2)',n,1);
    X = zeros(nEndpoints,1);
    Y = zeros(nEndpoints,1);

    for i = 1:n
        X(2*i-1) = features(i).x(1);
        Y(2*i-1) = features(i).y(1);
        X(2*i)   = features(i).x(end);
        Y(2*i)   = features(i).y(end);
    end

    cellSize = max(maxDistance,1);
    grid = containers.Map('KeyType','char','ValueType','any');
    for i = 1:nEndpoints
        key = sprintf('%d_%d',floor(X(i)/cellSize),floor(Y(i)/cellSize));
        if isKey(grid,key)
            values = grid(key);
            values(end+1,1) = i;
            grid(key) = values;
        else
            grid(key) = i;
        end
    end

    bestEndpoint = zeros(nEndpoints,1);
    bestDistance = inf(nEndpoints,1);
    bestTurn = inf(nEndpoints,1);

    for i = 1:nEndpoints
        ix = floor(X(i)/cellSize);
        iy = floor(Y(i)/cellSize);
        nearby = zeros(0,1);

        for dx = -1:1
            for dy = -1:1
                key = sprintf('%d_%d',ix+dx,iy+dy);
                if isKey(grid,key)
                    nearby = [nearby;grid(key)]; %#ok<AGROW>
                end
            end
        end

        nearby = unique(nearby);
        for jj = 1:numel(nearby)
            j = nearby(jj);
            if j == i || partOfEndpoint(j) == partOfEndpoint(i)
                continue;
            end

            if isequaln(features(partOfEndpoint(i)).IdS, ...
                    features(partOfEndpoint(j)).IdS)
                continue;
            end

            d = hypot(X(i)-X(j),Y(i)-Y(j));
            if d > maxDistance || d <= 0.05
                continue;
            end

            turn = fallbackEndpointTurn( ...
                features,partOfEndpoint(i),sideOfEndpoint(i), ...
                partOfEndpoint(j),sideOfEndpoint(j));
            if turn > maxTurn
                continue;
            end

            isBetter = d < bestDistance(i) - 1e-9 || ...
                (abs(d - bestDistance(i)) <= 1e-9 && turn < bestTurn(i));
            if isBetter
                bestEndpoint(i) = j;
                bestDistance(i) = d;
                bestTurn(i) = turn;
            end
        end
    end

    linkEndpointA = zeros(0,1);
    linkEndpointB = zeros(0,1);
    linkDistance = zeros(0,1);
    linkTurn = zeros(0,1);

    for i = 1:nEndpoints
        j = bestEndpoint(i);
        if j <= i || j == 0 || bestEndpoint(j) ~= i
            continue;
        end
        linkEndpointA(end+1,1) = i; %#ok<AGROW>
        linkEndpointB(end+1,1) = j; %#ok<AGROW>
        linkDistance(end+1,1) = bestDistance(i); %#ok<AGROW>
        linkTurn(end+1,1) = max(bestTurn(i),bestTurn(j)); %#ok<AGROW>
    end

    stats.EndpointLinks = numel(linkEndpointA);
    if isempty(linkEndpointA)
        stats.PartsAfter = numel(features);
        return;
    end

    adjacency = cell(n,1);
    for i = 1:n
        adjacency{i} = zeros(0,3);
    end

    for k = 1:numel(linkEndpointA)
        ea = linkEndpointA(k);
        eb = linkEndpointB(k);
        pa = partOfEndpoint(ea);
        pb = partOfEndpoint(eb);
        sa = sideOfEndpoint(ea);
        sb = sideOfEndpoint(eb);
        adjacency{pa}(end+1,:) = [pb sa sb]; %#ok<AGROW>
        adjacency{pb}(end+1,:) = [pa sb sa]; %#ok<AGROW>
    end

    visited = false(n,1);
    featuresOut = repmat(features(1),0,1);
    mergeGroup = 0;

    for root = 1:n
        if visited(root)
            continue;
        end

        component = root;
        queue = root;
        visited(root) = true;
        while ~isempty(queue)
            current = queue(1);
            queue(1) = [];
            if ~isscalar(current) || ~isfinite(current) || ...
                    current < 1 || current > n || current ~= fix(current)
                continue;
            end
            neighbours = adjacency{current}(:,1);
            neighbours = neighbours(isfinite(neighbours) & ...
                neighbours >= 1 & neighbours <= n & neighbours == fix(neighbours));
            for jj = 1:numel(neighbours)
                next = neighbours(jj);
                if next >= 1 && next <= n && ~visited(next)
                    visited(next) = true;
                    component(end+1,1) = next; %#ok<AGROW>
                    queue(end+1,1) = next; %#ok<AGROW>
                end
            end
        end

        if numel(component) == 1
            featuresOut(end+1,1) = features(root); %#ok<AGROW>
            continue;
        end

        degrees = cellfun(@(v)size(v,1),adjacency(component));
        if any(degrees > 2)
            featuresOut = [featuresOut;features(component)]; %#ok<AGROW>
            continue;
        end

        startPart = component(find(degrees == 1,1,'first'));
        if isempty(startPart)
            startPart = min(component);
        end

        [orderedParts,sideToPrevious,sideToNext] = ...
            orderFragmentMergeChain(startPart,adjacency);
        if numel(orderedParts) < 2
            featuresOut = [featuresOut;features(component)]; %#ok<AGROW>
            continue;
        end

        merged = orientFeatureForMerge( ...
            features(orderedParts(1)),sideToNext(1),false);
        observedLength = getObservedFeatureLength(merged);

        for kk = 2:numel(orderedParts)
            nextFeature = orientFeatureForMerge( ...
                features(orderedParts(kk)),sideToPrevious(kk),true);
            connectorLength = hypot( ...
                merged.x(end) - nextFeature.x(1), ...
                merged.y(end) - nextFeature.y(1));
            merged = appendFragmentFeature( ...
                merged,nextFeature,connectorLength);
            observedLength = observedLength + ...
                getObservedFeatureLength(nextFeature);
        end

        mergeGroup = mergeGroup + 1;
        merged.IdS = -1e9 - mergeGroup;
        merged.FeatureIndex = min([features(component).FeatureIndex]);
        merged.PartWithinFeature = 1;
        merged.observedLength_m = observedLength;
        featuresOut(end+1,1) = merged; %#ok<AGROW>

        stats.MergedGroups = stats.MergedGroups + 1;
        stats.MergedPairs = stats.MergedPairs + numel(orderedParts) - 1;
    end

    stats.PartsAfter = numel(featuresOut);
end

function merged = appendFragmentFeature(current,nextFeature,connectorLength)
%APPENDFRAGMENTFEATURE Concatenate two oriented features while preserving
% original endpoints and recording the short joining interval separately.

    currentLength = current.length_m;

    merged = current;
    merged.x = [current.x(:);nextFeature.x(:)];
    merged.y = [current.y(:);nextFeature.y(:)];
    merged = refreshFeatureGeometry(merged);

    if isfield(current,'SourcePartIntervals')
        merged.SourcePartIntervals = current.SourcePartIntervals;
    else
        merged.SourcePartIntervals = zeros(0,3);
    end
    if isfield(nextFeature,'SourcePartIntervals') && ...
            ~isempty(nextFeature.SourcePartIntervals)
        nextIntervals = nextFeature.SourcePartIntervals;
        nextIntervals(:,2:3) = nextIntervals(:,2:3) + ...
            currentLength + connectorLength;
        merged.SourcePartIntervals = ...
            [merged.SourcePartIntervals;nextIntervals];
    end

    if isfield(current,'MergeConnectorIntervals')
        merged.MergeConnectorIntervals = current.MergeConnectorIntervals;
    else
        merged.MergeConnectorIntervals = zeros(0,2);
    end
    merged.MergeConnectorIntervals(end+1,:) = ...
        [currentLength,currentLength + connectorLength];
    if isfield(nextFeature,'MergeConnectorIntervals') && ...
            ~isempty(nextFeature.MergeConnectorIntervals)
        nextConnectors = nextFeature.MergeConnectorIntervals + ...
            currentLength + connectorLength;
        merged.MergeConnectorIntervals = ...
            [merged.MergeConnectorIntervals;nextConnectors];
    end
end

function [orderedParts,sideToPrevious,sideToNext] = ...
    orderFragmentMergeChain(startPart,adjacency)

    orderedParts = zeros(0,1);
    sideToPrevious = zeros(0,1);
    sideToNext = zeros(0,1);
    previousPart = 0;
    currentPart = startPart;
    visited = false(numel(adjacency),1);

    while currentPart > 0 && ~visited(currentPart)
        visited(currentPart) = true;
        orderedParts(end+1,1) = currentPart; %#ok<AGROW>

        neighbours = adjacency{currentPart};
        if previousPart == 0
            incomingSide = 0;
        else
            incomingRows = find(neighbours(:,1) == previousPart,1,'first');
            if isempty(incomingRows)
                break;
            end
            incomingSide = neighbours(incomingRows,2);
        end
        sideToPrevious(end+1,1) = incomingSide; %#ok<AGROW>

        validNeighbour = isfinite(neighbours(:,1)) & ...
            neighbours(:,1) >= 1 & neighbours(:,1) <= numel(adjacency) & ...
            neighbours(:,1) == fix(neighbours(:,1));
        candidateRows = find(validNeighbour & ...
            neighbours(:,1) ~= previousPart);
        candidateRows = candidateRows(~visited(neighbours(candidateRows,1)));
        if isempty(candidateRows)
            nextRows = [];
        else
            nextRows = candidateRows(1);
        end
        if isempty(nextRows)
            sideToNext(end+1,1) = 0; %#ok<AGROW>
            break;
        end

        sideToNext(end+1,1) = neighbours(nextRows,2); %#ok<AGROW>
        previousPart = currentPart;
        currentPart = neighbours(nextRows,1);
    end

    if numel(orderedParts) > 1 && isempty(find(sideToNext == 0,1))
        orderedParts = zeros(0,1);
        sideToPrevious = zeros(0,1);
        sideToNext = zeros(0,1);
    end
end

function feature = orientFeatureForMerge(feature,connectionSide,asStart)

    if connectionSide == 0
        return;
    end

    shouldReverse = (asStart && connectionSide == 2) || ...
        (~asStart && connectionSide == 1);
    if shouldReverse
        oldLength = feature.length_m;
        feature.x = flipud(feature.x(:));
        feature.y = flipud(feature.y(:));
        feature = refreshFeatureGeometry(feature);
        if isfield(feature,'SourcePartIntervals') && ...
                ~isempty(feature.SourcePartIntervals)
            intervals = feature.SourcePartIntervals;
            intervals(:,2:3) = [oldLength - intervals(:,3), ...
                                oldLength - intervals(:,2)];
            feature.SourcePartIntervals = sortrows(intervals,2);
        end
        if isfield(feature,'MergeConnectorIntervals') && ...
                ~isempty(feature.MergeConnectorIntervals)
            intervals = feature.MergeConnectorIntervals;
            intervals = [oldLength - intervals(:,2), ...
                         oldLength - intervals(:,1)];
            feature.MergeConnectorIntervals = sortrows(intervals,1);
        end
    end
end

function length_m = getObservedFeatureLength(feature)
    if isfield(feature,'observedLength_m') && isfinite(feature.observedLength_m)
        length_m = feature.observedLength_m;
    else
        length_m = feature.length_m;
    end
end

function [x,y,nRemoved] = cleanPolylineVertices(x,y,tolerance)

    x = x(:);
    y = y(:);

    valid = isfinite(x) & isfinite(y);
    x = x(valid);
    y = y(valid);

    if numel(x) < 2
        nRemoved = 0;
        return;
    end

    keep = true(numel(x),1);
    lastKept = 1;

    for i = 2:numel(x)
        if hypot(x(i) - x(lastKept),y(i) - y(lastKept)) <= tolerance
            keep(i) = false;
        else
            lastKept = i;
        end
    end

    nRemoved = sum(~keep);
    x = x(keep);
    y = y(keep);
end

function feature = refreshFeatureGeometry(feature)
    feature.x = feature.x(:);
    feature.y = feature.y(:);
    feature.cum_m = polylineCumulativeDistance(feature.x,feature.y);
    feature.length_m = feature.cum_m(end);
    feature.startXY = [feature.x(1),feature.y(1)];
    feature.endXY   = [feature.x(end),feature.y(end)];
end

function value = cross2d(a,b)
    value = a(1)*b(2) - a(2)*b(1);
end

function parts = extractPolylineParts(PF)
%EXTRACTPOLYLINEPARTS Split multipart shapefile records into individual polylines.
    parts = struct('lon',{},'lat',{},'IdS',{}, ...
        'FeatureIndex',{},'PartWithinFeature',{});

    counter = 0;

    for i = 1:numel(PF)
        lon = PF(i).X(:);
        lat = PF(i).Y(:);
        valid = ~(isnan(lon) | isnan(lat));
        validIdx = find(valid);

        if isempty(validIdx)
            continue;
        end

        breaks = find(diff(validIdx) > 1);
        starts = [validIdx(1);validIdx(breaks+1)];
        ends   = [validIdx(breaks);validIdx(end)];

        for j = 1:numel(starts)
            idx = starts(j):ends(j);
            if numel(idx) < 2
                continue;
            end

            counter = counter + 1;
            parts(counter).lon = lon(idx);
            parts(counter).lat = lat(idx);

            if isfield(PF,'IdS')
                if isnumeric(PF(i).IdS)
                    parts(counter).IdS = double(PF(i).IdS);
                else
                    parts(counter).IdS = str2double(string(PF(i).IdS));
                end
            else
                parts(counter).IdS = i;
            end

            parts(counter).FeatureIndex = i;
            parts(counter).PartWithinFeature = j;
        end
    end
end

function [x,y] = lonlat2local(lon,lat,lon0,lat0)
    R = 6371008.8;
    x = deg2rad(lon - lon0) .* R .* cosd(lat0);
    y = deg2rad(lat - lat0) .* R;
end

function [lon,lat] = local2lonlat(x,y,lon0,lat0)
    R = 6371008.8;
    lon = lon0 + rad2deg(x ./ (R * cosd(lat0)));
    lat = lat0 + rad2deg(y ./ R);
end

function cum = polylineCumulativeDistance(x,y)
    cum = [0;cumsum(hypot(diff(x),diff(y)))];
end

function [splitPositions,junctionTable] = findDynamicJunctions( ...
    original,junctionTolerance,minimumSplitDistance,mergeTolerance)
%FINDDYNAMICJUNCTIONS Project trace tips onto nearby trace interiors to create
% optional topological junctions without modifying observed coordinates.

    n = numel(original);
    splitPositions = cell(n,1);

    for i = 1:n
        splitPositions{i} = [0;original(i).length_m];
    end

    TipPart = [];
    TipEnd = [];
    TipX = [];
    TipY = [];
    ReceiverPart = [];
    AlongReceiver_m = [];
    Distance_m = [];
    ProjectionX = [];
    ProjectionY = [];

    for iTipPart = 1:n
        tipCoordinates = [ ...
            original(iTipPart).startXY; ...
            original(iTipPart).endXY];

        for iEnd = 1:2
            qx = tipCoordinates(iEnd,1);
            qy = tipCoordinates(iEnd,2);

            for j = 1:n
                if j == iTipPart
                    continue;
                end

                [d,s,xp,yp] = projectPointOnPolyline( ...
                    qx,qy,original(j).x,original(j).y,original(j).cum_m);

                if d > junctionTolerance
                    continue;
                end

                if s <= minimumSplitDistance || ...
                        s >= original(j).length_m - minimumSplitDistance
                    continue;
                end

                splitPositions{j}(end+1,1) = s; %#ok<AGROW>

                TipPart(end+1,1) = iTipPart; %#ok<AGROW>
                TipEnd(end+1,1) = iEnd; %#ok<AGROW>
                TipX(end+1,1) = qx; %#ok<AGROW>
                TipY(end+1,1) = qy; %#ok<AGROW>
                ReceiverPart(end+1,1) = j; %#ok<AGROW>
                AlongReceiver_m(end+1,1) = s; %#ok<AGROW>
                Distance_m(end+1,1) = d; %#ok<AGROW>
                ProjectionX(end+1,1) = xp; %#ok<AGROW>
                ProjectionY(end+1,1) = yp; %#ok<AGROW>
            end
        end
    end

    for i = 1:n
        splitPositions{i} = mergeCloseValues( ...
            sort(splitPositions{i}),mergeTolerance);
    end

    junctionTable = table(TipPart,TipEnd,TipX,TipY,ReceiverPart, ...
        AlongReceiver_m,Distance_m,ProjectionX,ProjectionY);
end

function values = mergeCloseValues(values,tolerance)

    if isempty(values)
        return;
    end

    values = sort(values(:));
    merged = values(1);

    for i = 2:numel(values)
        if values(i) - merged(end) <= tolerance
            merged(end) = mean([merged(end),values(i)]);
        else
            merged(end+1,1) = values(i); %#ok<AGROW>
        end
    end

    values = merged;
end

function [splitPositions,records] = addDouglasPeuckerSplitPositions( ...
    original,splitPositions,mergeTolerance,minTolerance,maxTolerance,lengthFraction)
%ADDDOUGLASPEUCKERSPLITPOSITIONS Identify geometrically significant internal
% vertices along each trace using adaptive Douglas-Peucker simplification.

    OriginalPartIndex = zeros(0,1);
    VertexIndex = zeros(0,1);
    AlongFeature_m = zeros(0,1);
    X_m = zeros(0,1);
    Y_m = zeros(0,1);
    Tolerance_m = zeros(0,1);

    for i = 1:numel(original)
        tolerance = max(minTolerance, ...
            min(maxTolerance,lengthFraction * original(i).length_m));

        indices = douglasPeuckerIndices( ...
            original(i).x,original(i).y,tolerance);

        indices = indices(indices > 1 & indices < numel(original(i).x));

        for k = 1:numel(indices)
            iv = indices(k);
            along = original(i).cum_m(iv);

            splitPositions{i}(end+1,1) = along; %#ok<AGROW>

            OriginalPartIndex(end+1,1) = i; %#ok<AGROW>
            VertexIndex(end+1,1) = iv; %#ok<AGROW>
            AlongFeature_m(end+1,1) = along; %#ok<AGROW>
            X_m(end+1,1) = original(i).x(iv); %#ok<AGROW>
            Y_m(end+1,1) = original(i).y(iv); %#ok<AGROW>
            Tolerance_m(end+1,1) = tolerance; %#ok<AGROW>
        end

        splitPositions{i} = mergeCloseValues( ...
            sort(splitPositions{i}),mergeTolerance);
    end

    records = table(OriginalPartIndex,VertexIndex,AlongFeature_m, ...
        X_m,Y_m,Tolerance_m);
end

function mask = identifySignificantExitNodes(nodes,records,tolerance)
    mask = false(height(nodes),1);
    for i = 1:height(records)
        d = hypot(nodes.X_m - records.X_m(i), ...
                  nodes.Y_m - records.Y_m(i));
        [dmin,j] = min(d);
        if dmin <= tolerance
            mask(j) = true;
        end
    end
end

function mask = identifyDynamicJunctionNodes(nodes,junctionRecords,tolerance)
    mask = false(height(nodes),1);
    if isempty(junctionRecords)
        return;
    end
    for i = 1:height(junctionRecords)
        d = hypot(nodes.X_m - junctionRecords.ProjectionX(i), ...
                  nodes.Y_m - junctionRecords.ProjectionY(i));
        [dmin,j] = min(d);
        if dmin <= tolerance
            mask(j) = true;
        end
    end
end

function mask = identifySyntheticObservedBoundaryNodes(nodes,traceEdges)
    mask = false(height(nodes),1);
    if isempty(traceEdges)
        return;
    end

    nodeIDs  = [traceEdges.Node1; traceEdges.Node2];
    partIDs  = [traceEdges.OriginalPartIndex; traceEdges.OriginalPartIndex];
    observed = [traceEdges.IsObservedTrace; traceEdges.IsObservedTrace];

    [groupID,groupNode,~] = findgroups(nodeIDs,partIDs);
    hasObserved  = splitapply(@any,observed,groupID);
    hasSynthetic = splitapply(@(x) any(~x),observed,groupID);

    boundaryNodeIDs = unique(groupNode(hasObserved & hasSynthetic));
    mask = ismember(nodes.NodeID,boundaryNodeIDs);
end

function indices = douglasPeuckerIndices(x,y,tolerance)

    x = x(:);
    y = y(:);
    n = numel(x);

    if n <= 2 || tolerance <= 0
        indices = (1:n)';
        return;
    end

    keep = false(n,1);
    keep([1 n]) = true;

    stackStart = 1;
    stackEnd = n;

    while ~isempty(stackStart)
        i1 = stackStart(end);
        i2 = stackEnd(end);
        stackStart(end) = [];
        stackEnd(end) = [];

        if i2 <= i1 + 1
            continue;
        end

        distance = pointToSegmentDistanceDP( ...
            x(i1+1:i2-1),y(i1+1:i2-1), ...
            x(i1),y(i1),x(i2),y(i2));

        [maximumDistance,localIndex] = max(distance);

        if maximumDistance > tolerance
            splitIndex = i1 + localIndex;
            keep(splitIndex) = true;

            stackStart(end+1,1) = i1; %#ok<AGROW>
            stackEnd(end+1,1)   = splitIndex; %#ok<AGROW>
            stackStart(end+1,1) = splitIndex; %#ok<AGROW>
            stackEnd(end+1,1)   = i2; %#ok<AGROW>
        end
    end

    indices = find(keep);
end

function distance = pointToSegmentDistanceDP(px,py,x1,y1,x2,y2)

    vx = x2 - x1;
    vy = y2 - y1;
    lengthSquared = vx^2 + vy^2;

    if lengthSquared <= 0
        distance = hypot(px - x1,py - y1);
        return;
    end

    t = ((px - x1)*vx + (py - y1)*vy) / lengthSquared;
    t = max(0,min(1,t));

    projectionX = x1 + t*vx;
    projectionY = y1 + t*vy;

    distance = hypot(px - projectionX,py - projectionY);
end

function edges = splitOriginalFeatures(original,splitPositions,tolerance)
%SPLITORIGINALFEATURES Partition each polyline at split positions while
% preserving all intermediate mapped vertices.

    edges = struct('OriginalPartIndex',{},'IdS',{},'x',{},'y',{}, ...
        'StartAlong_m',{},'EndAlong_m',{},'Length_m',{}, ...
        'IsObservedTrace',{});

    counter = 0;

    for i = 1:numel(original)
        cuts = splitPositions{i};
        if isfield(original(i),'MergeConnectorIntervals') && ...
                ~isempty(original(i).MergeConnectorIntervals)
            cuts = [cuts;original(i).MergeConnectorIntervals(:)]; %#ok<AGROW>
        end
        cuts(1) = 0;
        cuts(end) = original(i).length_m;
        cuts = mergeCloseValues(cuts,tolerance);
        cuts(1) = 0;
        cuts(end) = original(i).length_m;

        for k = 1:numel(cuts) - 1
            s1 = cuts(k);
            s2 = cuts(k+1);

            if s2 - s1 <= tolerance
                continue;
            end

            [xs,ys] = slicePolylineByDistance( ...
                original(i).x,original(i).y,original(i).cum_m,s1,s2);

            if numel(xs) < 2
                continue;
            end

            counter = counter + 1;
            edges(counter).OriginalPartIndex = i;
            edges(counter).IdS = original(i).IdS;
            edges(counter).x = xs;
            edges(counter).y = ys;
            edges(counter).StartAlong_m = s1;
            edges(counter).EndAlong_m = s2;
            edges(counter).Length_m = s2 - s1;
            isMergeConnector = false;
            if isfield(original(i),'MergeConnectorIntervals') && ...
                    ~isempty(original(i).MergeConnectorIntervals)
                midpoint = 0.5*(s1 + s2);
                intervals = original(i).MergeConnectorIntervals;
                isMergeConnector = any(midpoint >= intervals(:,1) - tolerance & ...
                    midpoint <= intervals(:,2) + tolerance);
            end
            edges(counter).IsObservedTrace = ~isMergeConnector;
        end
    end
end

function [xs,ys] = slicePolylineByDistance(x,y,cum,s1,s2)

    [x1,y1] = pointAtDistance(x,y,cum,s1);
    [x2,y2] = pointAtDistance(x,y,cum,s2);

    internal = find(cum > s1 & cum < s2);

    xs = [x1;x(internal);x2];
    ys = [y1;y(internal);y2];

    keep = [true;hypot(diff(xs),diff(ys)) > 1e-9];
    xs = xs(keep);
    ys = ys(keep);
end

function [xp,yp] = pointAtDistance(x,y,cum,s)

    if s <= 0
        xp = x(1); yp = y(1); return;
    end

    if s >= cum(end)
        xp = x(end); yp = y(end); return;
    end

    k = find(cum <= s,1,'last');

    if k == numel(cum)
        xp = x(end); yp = y(end); return;
    end

    ds = cum(k+1) - cum(k);

    if ds <= 0
        t = 0;
    else
        t = (s - cum(k)) / ds;
    end

    xp = x(k) + t*(x(k+1) - x(k));
    yp = y(k) + t*(y(k+1) - y(k));
end

function [distance,along,xp,yp] = projectPointOnPolyline(qx,qy,x,y,cum)

    bestD2 = Inf;
    along = NaN;
    xp = NaN;
    yp = NaN;

    for k = 1:numel(x) - 1
        vx = x(k+1) - x(k);
        vy = y(k+1) - y(k);
        len2 = vx^2 + vy^2;

        if len2 <= 0
            continue;
        end

        t = ((qx - x(k))*vx + (qy - y(k))*vy) / len2;
        t = max(0,min(1,t));

        xn = x(k) + t*vx;
        yn = y(k) + t*vy;
        d2 = (qx - xn)^2 + (qy - yn)^2;

        if d2 < bestD2
            bestD2 = d2;
            xp = xn;
            yp = yn;
            along = cum(k) + t*sqrt(len2);
        end
    end

    distance = sqrt(bestD2);
end

function [nodes,traceEdges] = buildSnappedTraceGraph(rawEdges,snapTol,original)

    endpointXY = zeros(2*numel(rawEdges),2);

    for i = 1:numel(rawEdges)
        endpointXY(2*i-1,:) = [rawEdges(i).x(1),rawEdges(i).y(1)];
        endpointXY(2*i,:)   = [rawEdges(i).x(end),rawEdges(i).y(end)];
    end

    [nodeXY,endpointNode] = clusterPoints(endpointXY,snapTol);

    nNodes = size(nodeXY,1);
    nodes = table((1:nNodes)',nodeXY(:,1),nodeXY(:,2), ...
        'VariableNames',{'NodeID','X_m','Y_m'});

    nE = numel(rawEdges);

    EdgeID = (1:nE)';
    Node1 = zeros(nE,1);
    Node2 = zeros(nE,1);
    EdgeType = repmat("TRACE",nE,1);
    Length_m = zeros(nE,1);
    OriginalPartIndex = zeros(nE,1);
    IdS = zeros(nE,1);
    StartAlong_m = zeros(nE,1);
    EndAlong_m = zeros(nE,1);
    IsObservedTrace = true(nE,1);
    XGeom = cell(nE,1);
    YGeom = cell(nE,1);

    for i = 1:nE
        Node1(i) = endpointNode(2*i-1);
        Node2(i) = endpointNode(2*i);
        Length_m(i) = rawEdges(i).Length_m;
        OriginalPartIndex(i) = rawEdges(i).OriginalPartIndex;
        IdS(i) = rawEdges(i).IdS;
        StartAlong_m(i) = rawEdges(i).StartAlong_m;
        EndAlong_m(i) = rawEdges(i).EndAlong_m;
        IsObservedTrace(i) = rawEdges(i).IsObservedTrace;
        XGeom{i} = rawEdges(i).x(:);
        YGeom{i} = rawEdges(i).y(:);
    end

    traceEdges = table(EdgeID,Node1,Node2,EdgeType,Length_m, ...
        OriginalPartIndex,IdS,StartAlong_m,EndAlong_m, ...
        IsObservedTrace,XGeom,YGeom);

    nodes.IsOriginalTip = false(height(nodes),1);

    originalTips = [];
    for i = 1:numel(original)
        originalTips = [originalTips;original(i).startXY;original(i).endXY]; %#ok<AGROW>
    end

    for i = 1:size(originalTips,1)
        d = hypot(nodes.X_m - originalTips(i,1),nodes.Y_m - originalTips(i,2));
        [dmin,j] = min(d);
        if dmin <= snapTol
            nodes.IsOriginalTip(j) = true;
        end
    end
end

function [centres,labels] = clusterPoints(points,tolerance)

    n = size(points,1);
    labels = zeros(n,1);
    centres = zeros(0,2);
    nClusters = 0;

    for i = 1:n
        if nClusters == 0
            nClusters = 1;
            centres(1,:) = points(i,:);
            labels(i) = 1;
            continue;
        end

        d = hypot(centres(:,1) - points(i,1),centres(:,2) - points(i,2));
        [dmin,j] = min(d);

        if dmin <= tolerance
            labels(i) = j;
            members = points(labels == j,:);
            centres(j,:) = mean(members,1);
        else
            nClusters = nClusters + 1;
            centres(nClusters,:) = points(i,:); %#ok<AGROW>
            labels(i) = nClusters;
        end
    end
end

function [nodes,traceEdges,adaptiveEdges,stats] = ...
    addAdaptiveTraceAttachments( ...
        nodes,traceEdges,maxDistance,minDistance,maxAttachmentsPerNode, ...
        nodeSnapTolerance,nearEndpointOffset_m,closeAnchorOffset_m)
%ADDADAPTIVETRACEATTACHMENTS Add local TRACE-to-TRACE entry points.
% For each significant exit node, finds the nearest point on a different
% observed trace within maxDistance, splits the receiving trace at that
% point, and creates a JUNCTION connector.

    stats = struct('NodesAdded',0,'ConnectorsAdded',0);

    emptyID = zeros(0,1);
    emptyXY = cell(0,1);
    adaptiveEdges = table(emptyID,emptyID,emptyID,strings(0,1), ...
        emptyID,emptyID,emptyID,emptyID,emptyID,true(0,1),emptyXY,emptyXY, ...
        'VariableNames',{'EdgeID','Node1','Node2','EdgeType', ...
        'Length_m','OriginalPartIndex','IdS','StartAlong_m', ...
        'EndAlong_m','IsObservedTrace','XGeom','YGeom'});

    if isempty(traceEdges) || maxAttachmentsPerNode <= 0
        return;
    end

    if ~ismember('IsAdaptiveAttachment',nodes.Properties.VariableNames)
        nodes.IsAdaptiveAttachment = false(height(nodes),1);
    end

    nNodesBefore = height(nodes);
    nodeParts = cell(nNodesBefore,1);
    traceRows = find(traceEdges.EdgeType=="TRACE" & traceEdges.IsObservedTrace);

    for i = 1:numel(traceRows)
        e = traceRows(i);
        p = traceEdges.OriginalPartIndex(e);
        if isfinite(p)
            nodeParts{traceEdges.Node1(e)}(end+1) = p; %#ok<AGROW>
            nodeParts{traceEdges.Node2(e)}(end+1) = p; %#ok<AGROW>
        end
    end
    for i = 1:nNodesBefore
        nodeParts{i} = unique(nodeParts{i});
    end

    sourceNodes = find(nodes.IsSignificantExit);
    pairGrid = buildNodeSpatialGrid(nodes,sourceNodes,maxDistance);
    splitCoords = cell(height(traceEdges),1);
    splitNodes = cell(height(traceEdges),1);

    connectorNode1 = zeros(0,1);
    connectorNode2 = zeros(0,1);
    connectorLength = zeros(0,1);
    connectorX = cell(0,1);
    connectorY = cell(0,1);

    for is = 1:numel(sourceNodes)
        sourceNode = sourceNodes(is);
        sourceParts = nodeParts{sourceNode};
        sx = nodes.X_m(sourceNode);
        sy = nodes.Y_m(sourceNode);

        candidateDistance = zeros(0,1);
        candidateEdge = zeros(0,1);
        candidateAlong = zeros(0,1);
        candidateX = zeros(0,1);
        candidateY = zeros(0,1);
        candidatePaired = false(0,1);

        pairedTargets = queryNodeSpatialGrid( ...
            pairGrid,nodes,sourceNode,maxDistance);
        for ip = 1:numel(pairedTargets)
            targetAnchor = pairedTargets(ip);

            if isempty(nodeParts{sourceNode}) || ...
                    isempty(nodeParts{targetAnchor})
                continue;
            end

            anchorDistance = hypot( ...
                nodes.X_m(sourceNode) - nodes.X_m(targetAnchor), ...
                nodes.Y_m(sourceNode) - nodes.Y_m(targetAnchor));
            if ~isfinite(anchorDistance) || anchorDistance > maxDistance
                continue;
            end

            [okPair,targetEdge,targetAlong,targetX,targetY,targetDistance] = ...
                makeNearAnchorAttachment( ...
                    nodes,traceEdges,traceRows,nodeParts, ...
                    sourceNode,targetAnchor,maxDistance, ...
                    closeAnchorOffset_m,nodeSnapTolerance);

            if ~okPair
                continue;
            end

            candidateDistance(end+1,1) = targetDistance; %#ok<AGROW>
            candidateEdge(end+1,1) = targetEdge; %#ok<AGROW>
            candidateAlong(end+1,1) = targetAlong; %#ok<AGROW>
            candidateX(end+1,1) = targetX; %#ok<AGROW>
            candidateY(end+1,1) = targetY; %#ok<AGROW>
            candidatePaired(end+1,1) = true; %#ok<AGROW>
        end

        for it = 1:numel(traceRows)
            e = traceRows(it);
            p = traceEdges.OriginalPartIndex(e);
            if ~isfinite(p) || any(sourceParts == p)
                continue;
            end

            x = traceEdges.XGeom{e};
            y = traceEdges.YGeom{e};
            cum = [0;cumsum(hypot(diff(x),diff(y)))];
            if cum(end) <= 0
                continue;
            end

            [d,along,xp,yp] = projectPointOnPolyline( ...
                sx,sy,x,y,cum);

            atStart = along <= nodeSnapTolerance;
            atEnd = along >= cum(end) - nodeSnapTolerance;
            if atStart || atEnd
                if cum(end) > 2*nodeSnapTolerance
                    offset = min(nearEndpointOffset_m,0.25*cum(end));
                    if atStart
                        along = max(nodeSnapTolerance,offset);
                    else
                        along = min(cum(end) - nodeSnapTolerance, ...
                            cum(end) - offset);
                    end
                    [xp,yp] = pointAtDistance(x,y,cum,along);
                    d = hypot(sx - xp,sy - yp);
                end
            end

            if ~isfinite(d) || d < minDistance || d > maxDistance || ...
                    along <= nodeSnapTolerance || ...
                    along >= cum(end) - nodeSnapTolerance
                continue;
            end

            candidateDistance(end+1,1) = d; %#ok<AGROW>
            candidateEdge(end+1,1) = e; %#ok<AGROW>
            candidateAlong(end+1,1) = along; %#ok<AGROW>
            candidateX(end+1,1) = xp; %#ok<AGROW>
            candidateY(end+1,1) = yp; %#ok<AGROW>
            candidatePaired(end+1,1) = false; %#ok<AGROW>
        end

        if isempty(candidateDistance)
            continue;
        end

        [~,order] = sortrows( ...
            [-double(candidatePaired),candidateDistance],[1 2]);
        nKeep = min(maxAttachmentsPerNode,numel(order));
        order = order(1:nKeep);

        for ik = 1:numel(order)
            k = order(ik);
            targetEdge = candidateEdge(k);
            targetPoint = [candidateX(k),candidateY(k)];

            [nodes,targetNode,wasAdded] = getOrAddIntersectionNode( ...
                nodes,targetPoint,nodeSnapTolerance);
            if ~ismember('IsAdaptiveAttachment',nodes.Properties.VariableNames)
                nodes.IsAdaptiveAttachment = false(height(nodes),1);
            end
            nodes.IsAdaptiveAttachment(targetNode) = true;
            nodes.IsSignificantExit(targetNode) = true;

            if wasAdded
                stats.NodesAdded = stats.NodesAdded + 1;
            end

            if targetNode == sourceNode
                continue;
            end

            duplicate = false;
            if ~isempty(connectorNode1)
                pair = sort([sourceNode,targetNode]);
                existingPairs = sort([connectorNode1,connectorNode2],2);
                duplicate = any(existingPairs(:,1) == pair(1) & ...
                    existingPairs(:,2) == pair(2));
            end
            if duplicate
                continue;
            end

            [splitCoords{targetEdge},splitNodes{targetEdge}] = ...
                appendSplitCoordinate( ...
                    splitCoords{targetEdge},splitNodes{targetEdge}, ...
                    targetPoint,targetNode,nodeSnapTolerance);

            connectorNode1(end+1,1) = sourceNode; %#ok<AGROW>
            connectorNode2(end+1,1) = targetNode; %#ok<AGROW>
            connectorLength(end+1,1) = hypot( ...
                nodes.X_m(sourceNode) - nodes.X_m(targetNode), ...
                nodes.Y_m(sourceNode) - nodes.Y_m(targetNode)); %#ok<AGROW>
            connectorX{end+1,1} = [nodes.X_m(sourceNode);nodes.X_m(targetNode)]; %#ok<AGROW>
            connectorY{end+1,1} = [nodes.Y_m(sourceNode);nodes.Y_m(targetNode)]; %#ok<AGROW>
            stats.ConnectorsAdded = stats.ConnectorsAdded + 1;
        end
    end

    traceEdges = splitEdgeTableAtIntersectionNodes( ...
        traceEdges,splitCoords,splitNodes,nodeSnapTolerance);

    n = numel(connectorNode1);
    adaptiveEdges = table((1:n)',connectorNode1,connectorNode2, ...
        repmat("JUNCTION",n,1),connectorLength, ...
        nan(n,1),nan(n,1),nan(n,1),nan(n,1),false(n,1),connectorX,connectorY, ...
        'VariableNames',{'EdgeID','Node1','Node2','EdgeType', ...
        'Length_m','OriginalPartIndex','IdS','StartAlong_m', ...
        'EndAlong_m','IsObservedTrace','XGeom','YGeom'});
end

function grid = buildNodeSpatialGrid(nodes,nodeIDs,cellSize)
    grid = struct('cellSize',cellSize,'map',[]);
    grid.map = containers.Map('KeyType','char','ValueType','any');

    if isempty(nodeIDs) || ~isfinite(cellSize) || cellSize <= 0
        return;
    end

    for i = 1:numel(nodeIDs)
        node = nodeIDs(i);
        ix = floor(nodes.X_m(node)/cellSize);
        iy = floor(nodes.Y_m(node)/cellSize);
        key = sprintf('%d_%d',ix,iy);

        if isKey(grid.map,key)
            members = grid.map(key);
            members(end+1,1) = node;
            grid.map(key) = members;
        else
            grid.map(key) = node;
        end
    end
end

function nodeIDs = queryNodeSpatialGrid(grid,nodes,sourceNode,maxDistance)
    nodeIDs = zeros(0,1);
    if isempty(grid.map) || ~isfinite(maxDistance) || maxDistance <= 0
        return;
    end

    cellSize = grid.cellSize;
    ix0 = floor(nodes.X_m(sourceNode)/cellSize);
    iy0 = floor(nodes.Y_m(sourceNode)/cellSize);
    candidates = zeros(0,1);

    for dx = -1:1
        for dy = -1:1
            key = sprintf('%d_%d',ix0+dx,iy0+dy);
            if isKey(grid.map,key)
                members = grid.map(key);
                candidates = [candidates;members(:)]; %#ok<AGROW>
            end
        end
    end

    if isempty(candidates)
        return;
    end

    candidates = unique(candidates);
    candidates(candidates == sourceNode) = [];
    d = hypot(nodes.X_m(candidates) - nodes.X_m(sourceNode), ...
              nodes.Y_m(candidates) - nodes.Y_m(sourceNode));
    nodeIDs = candidates(d <= maxDistance);
end

function [ok,edgeRow,along,xp,yp,dBest] = makeNearAnchorAttachment( ...
    nodes,traceEdges,traceRows,nodeParts,sourceNode,targetAnchor, ...
    maxDistance,closeAnchorOffset_m,nodeSnapTolerance)

    ok = false;
    edgeRow = NaN;
    along = NaN;
    xp = NaN;
    yp = NaN;
    dBest = Inf;

    sourceParts = nodeParts{sourceNode};
    targetParts = nodeParts{targetAnchor};
    targetParts = targetParts(~ismember(targetParts,sourceParts));
    if isempty(sourceParts) || isempty(targetParts)
        return;
    end

    for ip = 1:numel(targetParts)
        p = targetParts(ip);
        incident = traceRows(traceEdges.OriginalPartIndex(traceRows) == p & ...
            (traceEdges.Node1(traceRows) == targetAnchor | ...
             traceEdges.Node2(traceRows) == targetAnchor));

        for ii = 1:numel(incident)
            e = incident(ii);
            x = traceEdges.XGeom{e};
            y = traceEdges.YGeom{e};
            cum = [0;cumsum(hypot(diff(x),diff(y)))];
            L = cum(end);
            if L <= 2*nodeSnapTolerance
                continue;
            end

            dStart = hypot(nodes.X_m(targetAnchor) - x(1), ...
                           nodes.Y_m(targetAnchor) - y(1));
            dEnd = hypot(nodes.X_m(targetAnchor) - x(end), ...
                         nodes.Y_m(targetAnchor) - y(end));
            offset = min(closeAnchorOffset_m,0.25*L);

            if dStart <= nodeSnapTolerance
                s = max(nodeSnapTolerance,offset);
            elseif dEnd <= nodeSnapTolerance
                s = min(L - nodeSnapTolerance,L - offset);
            else
                continue;
            end

            [xCandidate,yCandidate] = pointAtDistance(x,y,cum,s);
            d = hypot(nodes.X_m(sourceNode) - xCandidate, ...
                      nodes.Y_m(sourceNode) - yCandidate);
            if ~isfinite(d) || d < nodeSnapTolerance || d > maxDistance
                continue;
            end

            if d < dBest
                ok = true;
                edgeRow = e;
                along = s;
                xp = xCandidate;
                yp = yCandidate;
                dBest = d;
            end
        end
    end
end

function junctionEdges = buildJunctionConnectorEdges( ...
    nodes,junctionRecords,snapTolerance)

    Node1 = zeros(0,1);
    Node2 = zeros(0,1);
    Length_m = zeros(0,1);
    XGeom = cell(0,1);
    YGeom = cell(0,1);

    for i = 1:height(junctionRecords)
        dTip = hypot(nodes.X_m - junctionRecords.TipX(i), ...
                     nodes.Y_m - junctionRecords.TipY(i));
        [tipDistance,tipNode] = min(dTip);

        dProjection = hypot(nodes.X_m - junctionRecords.ProjectionX(i), ...
                            nodes.Y_m - junctionRecords.ProjectionY(i));
        [projectionDistance,projectionNode] = min(dProjection);

        if tipDistance > 2*snapTolerance || projectionDistance > 2*snapTolerance
            continue;
        end

        if tipNode == projectionNode
            continue;
        end

        pair = sort([tipNode projectionNode]);

        if ~isempty(Node1)
            existing = sort([Node1 Node2],2);
            if any(existing(:,1) == pair(1) & existing(:,2) == pair(2))
                continue;
            end
        end

        Node1(end+1,1) = tipNode; %#ok<AGROW>
        Node2(end+1,1) = projectionNode; %#ok<AGROW>
        Length_m(end+1,1) = hypot( ...
            nodes.X_m(tipNode) - nodes.X_m(projectionNode), ...
            nodes.Y_m(tipNode) - nodes.Y_m(projectionNode)); %#ok<AGROW>
        XGeom{end+1,1} = [nodes.X_m(tipNode);nodes.X_m(projectionNode)]; %#ok<AGROW>
        YGeom{end+1,1} = [nodes.Y_m(tipNode);nodes.Y_m(projectionNode)]; %#ok<AGROW>
    end

    n = numel(Node1);
    EdgeID = (1:n)';
    EdgeType = repmat("JUNCTION",n,1);
    OriginalPartIndex = nan(n,1);
    IdS = nan(n,1);
    StartAlong_m = nan(n,1);
    EndAlong_m = nan(n,1);
    IsObservedTrace = false(n,1);

    junctionEdges = table(EdgeID,Node1,Node2,EdgeType,Length_m, ...
        OriginalPartIndex,IdS,StartAlong_m,EndAlong_m, ...
        IsObservedTrace,XGeom,YGeom);
end

function gapEdges = buildArtificialGapEdges( ...
    nodes,existingEdges,maxGap,minGap,mode,maxConnectionsPerExit)
%BUILDARTIFICIALGAPEDGES Generate admissible off-trace connections between
% graph nodes belonging to different original fault traces.

    existingPairs = sort([existingEdges.Node1 existingEdges.Node2],2);

    Node1 = zeros(0,1);
    Node2 = zeros(0,1);
    Length_m = zeros(0,1);
    XGeom = cell(0,1);
    YGeom = cell(0,1);

    if nargin < 6 || isempty(maxConnectionsPerExit)
        maxConnectionsPerExit = Inf;
    end

    nodeParts = cell(height(nodes),1);
    traceMask = existingEdges.EdgeType=="TRACE";
    traceRows = find(traceMask);

    for ii = 1:numel(traceRows)
        e = traceRows(ii);
        p = existingEdges.OriginalPartIndex(e);
        if isfinite(p)
            nodeParts{existingEdges.Node1(e)}(end+1) = p; %#ok<AGROW>
            nodeParts{existingEdges.Node2(e)}(end+1) = p; %#ok<AGROW>
        end
    end

    for i = 1:height(nodes)
        nodeParts{i} = unique(nodeParts{i});
    end

    switch lower(mode)
        case {'significanttoterminal','significanttosignificantandterminal'}
            nNodes = height(nodes);
            startNodes = find(nodes.IsSignificantExit);
            allOriginalTips = find(nodes.IsOriginalTip);
            allSignificantExits = find(nodes.IsSignificantExit);
            if strcmpi(mode,'significanttosignificantandterminal')
                candidateTargets = unique([allOriginalTips;allSignificantExits]);
            else
                candidateTargets = allOriginalTips;
            end

            p = existingEdges.OriginalPartIndex(traceRows);
            partValid = isfinite(p) & p >= 1 & p == fix(p);
            p = p(partValid);
            traceValidRows = traceRows(partValid);
            if isempty(p)
                partMembership = sparse(nNodes,0);
            else
                partMembership = sparse( ...
                    [existingEdges.Node1(traceValidRows); ...
                     existingEdges.Node2(traceValidRows)], ...
                    [p;p],true,nNodes,max(p));
            end

            existingAdjacency = sparse( ...
                [existingEdges.Node1;existingEdges.Node2], ...
                [existingEdges.Node2;existingEdges.Node1], ...
                true,nNodes,nNodes);

            incomingSources = cell(nNodes,1);

            capacity = 0;
            nMade = 0;
            Node1 = zeros(0,1);
            Node2 = zeros(0,1);
            Length_m = zeros(0,1);
            XGeom = cell(0,1);
            YGeom = cell(0,1);

            tProgress = tic;
            for is = 1:numel(startNodes)
                i = startNodes(is);

                candidateTips = candidateTargets(candidateTargets ~= i);
                if isempty(candidateTips)
                    continue;
                end

                d = hypot(nodes.X_m(candidateTips) - nodes.X_m(i), ...
                          nodes.Y_m(candidateTips) - nodes.Y_m(i));
                valid = d >= minGap & d <= maxGap;

                if any(valid) && ~isempty(nodeParts{i})
                    nearbyIdx = find(valid);
                    sharedPart = any(partMembership( ...
                        candidateTips(nearbyIdx),nodeParts{i}),2);
                    valid(nearbyIdx(full(sharedPart))) = false;
                end

                candidateTips = candidateTips(valid);
                d = d(valid);
                if isempty(candidateTips)
                    continue;
                end

                [d,order] = sort(d,'ascend');
                candidateTips = candidateTips(order);
                nKeep = min(maxConnectionsPerExit,numel(candidateTips));
                candidateTips = candidateTips(1:nKeep);
                d = d(1:nKeep);

                isExisting = full(existingAdjacency(i,candidateTips)).';
                isAlreadyCreated = ismember(candidateTips,incomingSources{i});
                keep = ~isExisting & ~isAlreadyCreated;
                candidateTips = candidateTips(keep);
                d = d(keep);
                nNew = numel(candidateTips);
                if nNew == 0
                    continue;
                end

                needed = nMade + nNew;
                if needed > capacity
                    capacity = max(needed,capacity + 50000);
                    Node1(capacity,1) = 0;
                    Node2(capacity,1) = 0;
                    Length_m(capacity,1) = 0;
                    XGeom{capacity,1} = [];
                    YGeom{capacity,1} = [];
                end

                nextRows = nMade + (1:nNew);
                Node1(nextRows) = i;
                Node2(nextRows) = candidateTips;
                Length_m(nextRows) = d;
                for k = 1:nNew
                    j = candidateTips(k);
                    ix = nextRows(k);
                    XGeom{ix} = [nodes.X_m(i);nodes.X_m(j)];
                    YGeom{ix} = [nodes.Y_m(i);nodes.Y_m(j)];
                    incomingSources{j}(end+1) = i;
                end
                nMade = needed;

                if mod(is,1000) == 0
                    fprintf(['  Gap construction: %d/%d exit nodes, ', ...
                             '%d connections (%.1f s)\n'], ...
                        is,numel(startNodes),nMade,toc(tProgress));
                end
            end

            Node1 = Node1(1:nMade);
            Node2 = Node2(1:nMade);
            Length_m = Length_m(1:nMade);
            XGeom = XGeom(1:nMade);
            YGeom = YGeom(1:nMade);
            fprintf('  Fast gap construction complete: %d edges (%.1f s)\n', ...
                nMade,toc(tProgress));

        otherwise
            for i = 1:height(nodes) - 1
                for j = i+1:height(nodes)
                    switch lower(mode)
                        case 'terminalonly'
                            allowed = nodes.IsTerminal(i) && nodes.IsTerminal(j);
                        case 'terminaltoall'
                            allowed = nodes.IsTerminal(i) || nodes.IsTerminal(j);
                        case 'all'
                            allowed = true;
                        otherwise
                            error('Unknown gapConnectionMode: %s',mode);
                    end

                    if ~allowed
                        continue;
                    end

                    pair = [i j];
                    if any(existingPairs(:,1) == pair(1) & ...
                           existingPairs(:,2) == pair(2))
                        continue;
                    end

                    d = hypot(nodes.X_m(i) - nodes.X_m(j), ...
                              nodes.Y_m(i) - nodes.Y_m(j));

                    if d < minGap || d > maxGap
                        continue;
                    end

                    Node1(end+1,1) = i; %#ok<AGROW>
                    Node2(end+1,1) = j; %#ok<AGROW>
                    Length_m(end+1,1) = d; %#ok<AGROW>
                    XGeom{end+1,1} = [nodes.X_m(i);nodes.X_m(j)]; %#ok<AGROW>
                    YGeom{end+1,1} = [nodes.Y_m(i);nodes.Y_m(j)]; %#ok<AGROW>
                end
            end
    end

    n = numel(Node1);
    EdgeID = (1:n)';
    EdgeType = repmat("GAP",n,1);
    OriginalPartIndex = nan(n,1);
    IdS = nan(n,1);
    StartAlong_m = nan(n,1);
    EndAlong_m = nan(n,1);
    IsObservedTrace = false(n,1);

    gapEdges = table(EdgeID,Node1,Node2,EdgeType,Length_m, ...
        OriginalPartIndex,IdS,StartAlong_m,EndAlong_m, ...
        IsObservedTrace,XGeom,YGeom);
end

function index = buildTraceSegmentIndex(edges,traceRows)
    X1 = zeros(0,1);
    Y1 = zeros(0,1);
    X2 = zeros(0,1);
    Y2 = zeros(0,1);
    TraceRow = zeros(0,1);

    for i = 1:numel(traceRows)
        e = traceRows(i);
        x = edges.XGeom{e};
        y = edges.YGeom{e};
        if numel(x) < 2
            continue;
        end

        keep = hypot(diff(x),diff(y)) > 0;
        if ~any(keep)
            continue;
        end

        idx = find(keep);
        X1 = [X1;x(idx)]; %#ok<AGROW>
        Y1 = [Y1;y(idx)]; %#ok<AGROW>
        X2 = [X2;x(idx+1)]; %#ok<AGROW>
        Y2 = [Y2;y(idx+1)]; %#ok<AGROW>
        TraceRow = [TraceRow;repmat(e,sum(keep),1)]; %#ok<AGROW>
    end

    index = struct( ...
        'X1',X1,'Y1',Y1,'X2',X2,'Y2',Y2, ...
        'MinX',min(X1,X2),'MaxX',max(X1,X2), ...
        'MinY',min(Y1,Y2),'MaxY',max(Y1,Y2), ...
        'TraceRow',TraceRow);
end

function [points,overlap] = indexedPolylineIntersectionPoints( ...
    sourceX,sourceY,index,tolerance_m)

    points = zeros(0,2);
    overlap = false;
    sourceX = sourceX(:);
    sourceY = sourceY(:);

    if numel(sourceX) < 2 || isempty(index.X1)
        return;
    end

    sourceMinX = min(sourceX) - tolerance_m;
    sourceMaxX = max(sourceX) + tolerance_m;
    sourceMinY = min(sourceY) - tolerance_m;
    sourceMaxY = max(sourceY) + tolerance_m;

    possible = index.MaxX >= sourceMinX & index.MinX <= sourceMaxX & ...
               index.MaxY >= sourceMinY & index.MinY <= sourceMaxY;
    segmentRows = find(possible);

    for ii = 1:numel(segmentRows)
        s = segmentRows(ii);
        q1 = [index.X1(s),index.Y1(s)];
        q2 = [index.X2(s),index.Y2(s)];

        qMinX = min(q1(1),q2(1)) - tolerance_m;
        qMaxX = max(q1(1),q2(1)) + tolerance_m;
        qMinY = min(q1(2),q2(2)) - tolerance_m;
        qMaxY = max(q1(2),q2(2)) + tolerance_m;

        sourceX1 = sourceX(1:end-1);
        sourceX2 = sourceX(2:end);
        sourceY1 = sourceY(1:end-1);
        sourceY2 = sourceY(2:end);
        sourcePossible = max(sourceX1,sourceX2) >= qMinX & ...
            min(sourceX1,sourceX2) <= qMaxX & ...
            max(sourceY1,sourceY2) >= qMinY & ...
            min(sourceY1,sourceY2) <= qMaxY;
        sourceRows = find(sourcePossible);

        for jj = 1:numel(sourceRows)
            k = sourceRows(jj);
            p1 = [sourceX(k),sourceY(k)];
            p2 = [sourceX(k+1),sourceY(k+1)];
            [segmentPoints,segmentOverlap] = segmentIntersectionPoints( ...
                p1,p2,q1,q2,tolerance_m);
            if ~isempty(segmentPoints)
                points = appendUniquePoints( ...
                    points,segmentPoints,tolerance_m);
            end
            overlap = overlap || segmentOverlap;
        end
    end
end

function [coords,ids] = appendSplitCoordinate(coords,ids,p,nodeID,tol)
    if isempty(coords)
        coords = p;
        ids = nodeID;
        return;
    end

    if all(hypot(coords(:,1) - p(1),coords(:,2) - p(2)) > tol)
        coords(end+1,:) = p; %#ok<AGROW>
        ids(end+1,1) = nodeID; %#ok<AGROW>
    end
end

function [nodes,nodeID,wasAdded] = ...
    getOrAddIntersectionNode(nodes,p,tolerance_m)

    d = hypot(nodes.X_m - p(1),nodes.Y_m - p(2));
    [dmin,nodeID] = min(d);
    if ~isempty(dmin) && dmin <= tolerance_m
        wasAdded = false;
        return;
    end

    nodeID = height(nodes) + 1;
    newRow = nodes(1,:);
    newRow.NodeID = nodeID;
    newRow.X_m = p(1);
    newRow.Y_m = p(2);

    names = nodes.Properties.VariableNames;
    if any(strcmp(names,'IsOriginalTip')),        newRow.IsOriginalTip = false; end
    if any(strcmp(names,'IsSignificantExit')),    newRow.IsSignificantExit = false; end
    if any(strcmp(names,'IsAdaptiveAttachment')), newRow.IsAdaptiveAttachment = false; end
    if any(strcmp(names,'TraceDegree')),          newRow.TraceDegree = 0; end
    if any(strcmp(names,'GraphDegree')),          newRow.GraphDegree = 0; end
    if any(strcmp(names,'IsTerminal')),           newRow.IsTerminal = false; end
    if any(strcmp(names,'IsJunction')),           newRow.IsJunction = false; end

    nodes = [nodes;newRow]; %#ok<AGROW>
    wasAdded = true;
end

function output = splitEdgeTableAtIntersectionNodes( ...
    edges,splitCoords,splitNodes,tolerance_m)

    output = edges([],:);

    for e = 1:height(edges)
        coords = splitCoords{e};
        nodeIDs = splitNodes{e};

        if isempty(coords)
            output = [output;edges(e,:)]; %#ok<AGROW>
            continue;
        end

        x = edges.XGeom{e};
        y = edges.YGeom{e};
        cum = [0;cumsum(hypot(diff(x),diff(y)))];
        edgeLength = cum(end);

        along = zeros(size(nodeIDs));
        for k = 1:numel(nodeIDs)
            [~,along(k)] = projectPointOnPolyline( ...
                coords(k,1),coords(k,2),x,y,cum);
        end

        valid = along > tolerance_m & along < edgeLength - tolerance_m;
        along = along(valid);
        nodeIDs = nodeIDs(valid);

        if isempty(along)
            output = [output;edges(e,:)]; %#ok<AGROW>
            continue;
        end

        [along,order] = sort(along);
        nodeIDs = nodeIDs(order);

        keep = true(size(along));
        for k = 2:numel(along)
            if along(k) - along(k-1) <= tolerance_m
                keep(k) = false;
            end
        end
        along = along(keep);
        nodeIDs = nodeIDs(keep);

        boundaryAlong = [0;along;edgeLength];
        boundaryNodes = [edges.Node1(e);nodeIDs(:);edges.Node2(e)];

        hasAlongBounds = isfinite(edges.StartAlong_m(e)) && ...
            isfinite(edges.EndAlong_m(e));
        origStart = edges.StartAlong_m(e);
        origDir   = sign(edges.EndAlong_m(e) - origStart);
        if origDir == 0
            origDir = 1;
        end

        for k = 1:numel(boundaryAlong) - 1
            s1 = boundaryAlong(k);
            s2 = boundaryAlong(k+1);
            if s2 - s1 <= tolerance_m
                continue;
            end

            [xs,ys] = slicePolylineByDistance(x,y,cum,s1,s2);
            row = edges(e,:);
            row.EdgeID = 0;
            row.Node1 = boundaryNodes(k);
            row.Node2 = boundaryNodes(k+1);
            row.Length_m = s2 - s1;
            if hasAlongBounds
                row.StartAlong_m = origStart + origDir * s1;
                row.EndAlong_m   = origStart + origDir * s2;
            end
            row.XGeom = {xs(:)};
            row.YGeom = {ys(:)};
            output = [output;row]; %#ok<AGROW>
        end
    end

    output.EdgeID = (1:height(output))';
end

function [bridgeEdges,bridgeAudit] = buildUniqueFallbackTraceBridges( ...
    nodes,existingEdges,original,compID,snapTolerance,maxDistance,maxTurn)

    emptyID = zeros(0,1);
    emptyXY = cell(0,1);
    bridgeEdges = table(emptyID,emptyID,emptyID,strings(0,1), ...
        emptyID,emptyID,emptyID,emptyID,emptyID,false(0,1),emptyXY,emptyXY, ...
        'VariableNames',{'EdgeID','Node1','Node2','EdgeType', ...
        'Length_m','OriginalPartIndex','IdS','StartAlong_m', ...
        'EndAlong_m','IsObservedTrace','XGeom','YGeom'});
    bridgeAudit = table(emptyID,emptyID,emptyID,emptyID,emptyID, ...
        emptyID,emptyID,emptyID,emptyID,emptyID,emptyID, ...
        'VariableNames',{'SourceComponent','TargetComponent', ...
        'Node1','Node2','Length_m','Distance_m','Turn_deg', ...
        'PartA','PartB','IdS_A','IdS_B'});

    if isempty(original) || height(nodes) == 0 || ...
            ~isfinite(maxDistance) || maxDistance <= 0 || maxTurn < 0
        return;
    end

    nParts = numel(original);
    nEndpoints = 2*nParts;
    Part = repelem((1:nParts)',2);
    Side = repmat((1:2)',nParts,1);
    X = zeros(nEndpoints,1);
    Y = zeros(nEndpoints,1);
    NodeID = zeros(nEndpoints,1);

    for i = 1:nParts
        X(2*i-1) = original(i).x(1);
        Y(2*i-1) = original(i).y(1);
        X(2*i)   = original(i).x(end);
        Y(2*i)   = original(i).y(end);
    end

    for i = 1:nEndpoints
        d = hypot(nodes.X_m - X(i),nodes.Y_m - Y(i));
        [~,j] = min(d);
        NodeID(i) = j;
    end

    cellSize = max(maxDistance,1);
    grid = containers.Map('KeyType','char','ValueType','any');
    for i = 1:nEndpoints
        key = sprintf('%d_%d',floor(X(i)/cellSize),floor(Y(i)/cellSize));
        if isKey(grid,key)
            values = grid(key);
            values(end+1,1) = i;
            grid(key) = values;
        else
            grid(key) = i;
        end
    end

    PartA = zeros(0,1); PartB = zeros(0,1);
    EndpointA = zeros(0,1); EndpointB = zeros(0,1);
    Distance_m = zeros(0,1); Turn_deg = zeros(0,1);
    endpointCandidateCount = zeros(nEndpoints,1);

    for i = 1:nEndpoints
        ix = floor(X(i)/cellSize);
        iy = floor(Y(i)/cellSize);
        nearby = zeros(0,1);
        for dx = -1:1
            for dy = -1:1
                key = sprintf('%d_%d',ix+dx,iy+dy);
                if isKey(grid,key)
                    nearby = [nearby;grid(key)]; %#ok<AGROW>
                end
            end
        end
        nearby = unique(nearby);

        for jj = 1:numel(nearby)
            j = nearby(jj);
            if j <= i || Part(i) == Part(j) || NodeID(i) == NodeID(j)
                continue;
            end
            if isequaln(original(Part(i)).IdS,original(Part(j)).IdS)
                continue;
            end

            d = hypot(nodes.X_m(NodeID(i)) - nodes.X_m(NodeID(j)), ...
                      nodes.Y_m(NodeID(i)) - nodes.Y_m(NodeID(j)));
            if d <= snapTolerance || d > maxDistance
                continue;
            end

            turn = fallbackEndpointTurn(original,Part(i),Side(i), ...
                Part(j),Side(j));
            if turn > maxTurn
                continue;
            end

            if Part(i) < Part(j)
                endpointA = i; endpointB = j;
            else
                endpointA = j; endpointB = i;
            end
            PartA(end+1,1) = Part(endpointA); %#ok<AGROW>
            PartB(end+1,1) = Part(endpointB); %#ok<AGROW>
            EndpointA(end+1,1) = endpointA; %#ok<AGROW>
            EndpointB(end+1,1) = endpointB; %#ok<AGROW>
            Distance_m(end+1,1) = d; %#ok<AGROW>
            Turn_deg(end+1,1) = turn; %#ok<AGROW>
            endpointCandidateCount(endpointA) = ...
                endpointCandidateCount(endpointA) + 1;
            endpointCandidateCount(endpointB) = ...
                endpointCandidateCount(endpointB) + 1;
        end
    end

    if isempty(PartA)
        return;
    end

    candidates = table(PartA,PartB,EndpointA,EndpointB, ...
        Distance_m,Turn_deg);
    candidates = sortrows(candidates, ...
        {'PartA','PartB','Distance_m','Turn_deg','EndpointA','EndpointB'});
    key = string(candidates.PartA) + "_" + string(candidates.PartB);
    [~,keep] = unique(key,'stable');
    candidates = candidates(keep,:);
    candidates.UniqueAtBothEnds = ...
        endpointCandidateCount(candidates.EndpointA) == 1 & ...
        endpointCandidateCount(candidates.EndpointB) == 1;

    candidates.Node1 = NodeID(candidates.EndpointA);
    candidates.Node2 = NodeID(candidates.EndpointB);
    candidates.CompA = compID(candidates.Node1);
    candidates.CompB = compID(candidates.Node2);
    candidates = candidates(candidates.UniqueAtBothEnds,:);
    if isempty(candidates)
        return;
    end
    existingPairs = sort([existingEdges.Node1 existingEdges.Node2],2);
    candidatePairs = sort([candidates.Node1 candidates.Node2],2);
    [~,uniqueNodePair] = unique(candidatePairs,'rows','stable');
    candidates = candidates(uniqueNodePair,:);
    candidatePairs = candidatePairs(uniqueNodePair,:);
    alreadyPresent = ismember(candidatePairs,existingPairs,'rows');
    candidates = candidates(~alreadyPresent,:);
    if isempty(candidates)
        return;
    end

    candidates = sortrows(candidates, ...
        {'Distance_m','Turn_deg','CompA','CompB','PartA','PartB'});

    n = height(candidates);
    Node1 = candidates.Node1;
    Node2 = candidates.Node2;
    Length_m = candidates.Distance_m;
    EdgeID = (1:n)';
    EdgeType = repmat("GAP",n,1);
    OriginalPartIndex = nan(n,1);
    IdS = nan(n,1);
    StartAlong_m = nan(n,1);
    EndAlong_m = nan(n,1);
    IsObservedTrace = false(n,1);
    XGeom = cell(n,1);
    YGeom = cell(n,1);
    for k = 1:n
        XGeom{k} = [nodes.X_m(Node1(k));nodes.X_m(Node2(k))];
        YGeom{k} = [nodes.Y_m(Node1(k));nodes.Y_m(Node2(k))];
    end
    bridgeEdges = table(EdgeID,Node1,Node2,EdgeType,Length_m, ...
        OriginalPartIndex,IdS,StartAlong_m,EndAlong_m, ...
        IsObservedTrace,XGeom,YGeom);

    SourceComponent = candidates.CompA;
    TargetComponent = candidates.CompB;
    PartA = candidates.PartA;
    PartB = candidates.PartB;
    IdS_A = nan(n,1);
    IdS_B = nan(n,1);
    for k = 1:n
        IdS_A(k) = original(PartA(k)).IdS;
        IdS_B(k) = original(PartB(k)).IdS;
    end
    bridgeAudit = table(SourceComponent,TargetComponent,Node1,Node2, ...
        Length_m,candidates.Distance_m,candidates.Turn_deg, ...
        PartA,PartB,IdS_A,IdS_B, ...
        'VariableNames',{'SourceComponent','TargetComponent', ...
        'Node1','Node2','Length_m','Distance_m','Turn_deg', ...
        'PartA','PartB','IdS_A','IdS_B'});
end

function turn = fallbackEndpointTurn(original,partA,sideA,partB,sideB)
    vectorA = fallbackInwardEndpointVector(original(partA),sideA);
    vectorB = fallbackInwardEndpointVector(original(partB),sideB);
    cosine = max(-1,min(1,dot(vectorA,vectorB)));
    turn = 180 - acosd(cosine);
end

function vector = fallbackInwardEndpointVector(part,side)
    x = part.x(:);
    y = part.y(:);
    cum = part.cum_m(:);
    length_m = cum(end);
    step = min(20,max(0.5,0.25*length_m));
    if side == 1
        [xInside,yInside] = pointAtDistance(x,y,cum,step);
        vector = [xInside - x(1),yInside - y(1)];
    else
        [xInside,yInside] = pointAtDistance(x,y,cum,max(0,length_m - step));
        vector = [xInside - x(end),yInside - y(end)];
    end
    normValue = hypot(vector(1),vector(2));
    if normValue <= eps
        vector = [1 0];
    else
        vector = vector / normValue;
    end
end

function [bridgeEdges,bridgeAudit] = buildMinimalIntercomponentBridges( ...
    nodes,existingEdges,compID,maxGap,minGap,mode)
%BUILDMINIMALINTERCOMPONENTBRIDGES Add a minimum-length Kruskal spanning
% forest of admissible cross-component bridges when components remain isolated.

    emptyID = zeros(0,1);
    emptyXY = cell(0,1);
    bridgeEdges = table(emptyID,emptyID,emptyID,strings(0,1), ...
        emptyID,emptyID,emptyID,emptyID,emptyID,false(0,1),emptyXY,emptyXY, ...
        'VariableNames',{'EdgeID','Node1','Node2','EdgeType', ...
        'Length_m','OriginalPartIndex','IdS','StartAlong_m', ...
        'EndAlong_m','IsObservedTrace','XGeom','YGeom'});
    bridgeAudit = table(emptyID,emptyID,emptyID,emptyID,emptyID, ...
        'VariableNames',{'SourceComponent','TargetComponent', ...
        'Node1','Node2','Length_m'});

    if ~ismember(lower(mode), ...
            {'significanttoterminal','significanttosignificantandterminal'})
        warning('BSR:FallbackUnsupportedMode', ...
            'Fallback is not implemented for gap mode %s.',mode);
        return;
    end
    nComp = max(compID);
    if nComp <= 1, return; end
    nNodes = height(nodes);
    significantExits = find(nodes.IsSignificantExit);
    originalTips = find(nodes.IsOriginalTip);
    if strcmpi(mode,'significanttosignificantandterminal')
        targetNodes = unique([originalTips;significantExits]);
    else
        targetNodes = originalTips;
    end
    if isempty(targetNodes) || isempty(significantExits), return; end

    isTrace = existingEdges.EdgeType=="TRACE";
    r = find(isTrace);
    p = existingEdges.OriginalPartIndex(r);
    validP = isfinite(p) & p >= 1 & p == fix(p);
    p = p(validP);
    r = r(validP);
    if isempty(p)
        membership = sparse(nNodes,0);
    else
        membership = sparse( ...
            [existingEdges.Node1(r);existingEdges.Node2(r)], ...
            [p;p],true,nNodes,max(p));
    end

    bestDist = inf(nComp,nComp);
    bestSource = zeros(nComp,nComp);
    bestTarget = zeros(nComp,nComp);
    targetComp = compID(targetNodes);
    tx = nodes.X_m(targetNodes);
    ty = nodes.Y_m(targetNodes);

    for k = 1:numel(significantExits)
        i = significantExits(k);
        ci = compID(i);
        cross = targetComp ~= ci & targetNodes ~= i;
        if ~any(cross), continue; end
        t = targetNodes(cross);
        cc = targetComp(cross);
        d = hypot(tx(cross) - nodes.X_m(i), ...
                  ty(cross) - nodes.Y_m(i));
        admissible = d >= minGap & d <= maxGap;
        if ~any(admissible), continue; end
        t = t(admissible);
        cc = cc(admissible);
        d = d(admissible);
        if ~isempty(p)
            originalParts = find(membership(i,:));
            if ~isempty(originalParts)
                sharesPart = any(membership(t,originalParts),2);
                keep = ~full(sharesPart);
                t = t(keep); cc = cc(keep); d = d(keep);
            end
        end
        if isempty(t), continue; end

        otherComp = unique(cc(:)');
        for j = otherComp
            mask = (cc == j);
            [dmin,which] = min(d(mask));
            targets = t(mask);
            target = targets(which);
            a = min(ci,j);
            b = max(ci,j);
            isBetter = dmin < bestDist(a,b);
            if dmin == bestDist(a,b)
                isBetter = i < bestSource(a,b) || ...
                    (i == bestSource(a,b) && target < bestTarget(a,b));
            end
            if isBetter
                bestDist(a,b) = dmin;
                bestSource(a,b) = i;
                bestTarget(a,b) = target;
            end
        end
    end

    [ca,cb] = find(isfinite(bestDist) & triu(true(nComp),1));
    if isempty(ca)
        fprintf('  FALLBACK: no admissible component bridge found.\n');
        return;
    end
    indices = sub2ind([nComp nComp],ca,cb);
    candidateTable = table( ...
        ca,cb,bestSource(indices),bestTarget(indices),bestDist(indices), ...
        'VariableNames',{'CompA','CompB','Source','Target','Length'});
    candidateTable = sortrows(candidateTable, ...
        {'Length','CompA','CompB','Source','Target'});

    parent = (1:nComp)';
    keepIdx = zeros(0,1);
    for k = 1:height(candidateTable)
        a = candidateTable.CompA(k);
        b = candidateTable.CompB(k);
        while parent(a) ~= a, a = parent(a); end
        while parent(b) ~= b, b = parent(b); end
        if a == b, continue; end
        parent(b) = a;
        keepIdx(end+1,1) = k; %#ok<AGROW>
        if numel(keepIdx) >= nComp - 1, break; end
    end
    chosen = candidateTable(keepIdx,:);
    n = height(chosen);
    if n == 0, return; end
    Node1 = chosen.Source;
    Node2 = chosen.Target;
    Length_m = chosen.Length;
    EdgeID = (1:n)';
    EdgeType = repmat("GAP",n,1);
    OriginalPartIndex = nan(n,1);
    IdS = nan(n,1);
    StartAlong_m = nan(n,1);
    EndAlong_m = nan(n,1);
    IsObservedTrace = false(n,1);
    XGeom = cell(n,1);
    YGeom = cell(n,1);
    for k = 1:n
        XGeom{k} = [nodes.X_m(Node1(k));nodes.X_m(Node2(k))];
        YGeom{k} = [nodes.Y_m(Node1(k));nodes.Y_m(Node2(k))];
    end
    bridgeEdges = table(EdgeID,Node1,Node2,EdgeType,Length_m, ...
        OriginalPartIndex,IdS,StartAlong_m,EndAlong_m, ...
        IsObservedTrace,XGeom,YGeom);
    SourceComponent = compID(Node1);
    TargetComponent = compID(Node2);
    bridgeAudit = table(SourceComponent,TargetComponent,Node1,Node2,Length_m);
    fprintf('  FALLBACK: %d minimum inter-component bridge(s):\n',n);
    for k = 1:n
        fprintf('    %d -> %d: %.1f m (nodes %d -> %d)\n', ...
            SourceComponent(k),TargetComponent(k),Length_m(k), ...
            Node1(k),Node2(k));
    end
    if n < nComp - 1
        warning('BSR:IncompleteFallbackForest', ...
            ['The fallback spanning forest leaves %d of %d original ', ...
             'components disconnected under the same geometric criteria.'], ...
            nComp - n,nComp);
    end
end

function allEdges = concatenateEdgeTables(traceEdges,gapEdges)
    if ~ismember('IsObservedTrace',traceEdges.Properties.VariableNames)
        traceEdges.IsObservedTrace = traceEdges.EdgeType=="TRACE";
    end
    if ~ismember('IsObservedTrace',gapEdges.Properties.VariableNames)
        gapEdges.IsObservedTrace = gapEdges.EdgeType=="TRACE";
    end
    allEdges = [traceEdges;gapEdges];
    allEdges.EdgeID = (1:height(allEdges))';
end

function tipNodes = identifyOriginalTipNodes(original,nodes,tolerance)

    TipID = [];
    NodeID = [];
    OriginalPartIndex = [];
    EndCode = [];
    X_m = [];
    Y_m = [];

    counter = 0;

    for i = 1:numel(original)
        coordinates = [original(i).startXY;original(i).endXY];

        for e = 1:2
            d = hypot(nodes.X_m - coordinates(e,1),nodes.Y_m - coordinates(e,2));
            [dmin,j] = min(d);

            if dmin > tolerance
                continue;
            end

            counter = counter + 1;
            TipID(counter,1) = counter; %#ok<AGROW>
            NodeID(counter,1) = j; %#ok<AGROW>
            OriginalPartIndex(counter,1) = i; %#ok<AGROW>
            EndCode(counter,1) = e; %#ok<AGROW>
            X_m(counter,1) = nodes.X_m(j); %#ok<AGROW>
            Y_m(counter,1) = nodes.Y_m(j); %#ok<AGROW>
        end
    end

    tipNodes = table(TipID,NodeID,OriginalPartIndex,EndCode,X_m,Y_m);
    [~,ia] = unique(tipNodes.NodeID,'stable');
    tipNodes = tipNodes(ia,:);
end

function [candidateTips,pairs,startTips,endTips] = ...
    chooseOppositeExtremeTipPairs( ...
        tipNodes,globalNodeProgress,nExtremePerSide,maxPairs)

    [~,ia] = unique(tipNodes.NodeID,'stable');
    uniqueTips = tipNodes(ia,:);

    if isempty(uniqueTips)
        candidateTips = uniqueTips;
        startTips = uniqueTips;
        endTips = uniqueTips;
        pairs = table( ...
            zeros(0,1),zeros(0,1),zeros(0,1), ...
            'VariableNames',{'StartNode','EndNode','ProgressSpan_m'});
        return;
    end

    progress = globalNodeProgress(uniqueTips.NodeID);
    [~,order] = sort(progress,'ascend');
    uniqueTips = uniqueTips(order,:);

    nAvailable = height(uniqueTips);
    nSide = min(nExtremePerSide,floor(nAvailable/2));

    if nSide < 1
        candidateTips = uniqueTips;
        startTips = uniqueTips([],:);
        endTips = uniqueTips([],:);
        pairs = table( ...
            zeros(0,1),zeros(0,1),zeros(0,1), ...
            'VariableNames',{'StartNode','EndNode','ProgressSpan_m'});
        return;
    end

    startTips = uniqueTips(1:nSide,:);
    endTips = uniqueTips(end-nSide+1:end,:);

    sharedNodeIDs = intersect(startTips.NodeID,endTips.NodeID);
    if ~isempty(sharedNodeIDs)
        endTips = endTips(~ismember(endTips.NodeID,sharedNodeIDs),:);
    end

    candidateTips = [startTips;endTips];
    [~,ia] = unique(candidateTips.NodeID,'stable');
    candidateTips = candidateTips(ia,:);

    if isempty(startTips) || isempty(endTips)
        pairs = table( ...
            zeros(0,1),zeros(0,1),zeros(0,1), ...
            'VariableNames',{'StartNode','EndNode','ProgressSpan_m'});
        return;
    end

    [startGrid,endGrid] = ndgrid(startTips.NodeID,endTips.NodeID);

    StartNode = startGrid(:);
    EndNode = endGrid(:);

    valid = StartNode ~= EndNode;
    StartNode = StartNode(valid);
    EndNode = EndNode(valid);

    ProgressSpan_m = abs( ...
        globalNodeProgress(EndNode) - ...
        globalNodeProgress(StartNode));

    pairs = table(StartNode,EndNode,ProgressSpan_m);
    pairs = unique(pairs,'rows','stable');
    pairs = sortrows(pairs,'ProgressSpan_m','descend');

    if isfinite(maxPairs) && height(pairs) > maxPairs
        pairs = pairs(1:maxPairs,:);
    end
end

function cache = prepareBSRStateGraph(nodes,edges,maxTurn)
%PREPAREBSRSTATEGRAPH Build the directed line-state transition graph.

    nEdges = height(edges);
    nStates = 2*nEdges;
    edgeID = repelem((1:nEdges)',2);
    direction = repmat([1;-1],nEdges,1);
    startNode = zeros(nStates,1);
    endNode = zeros(nStates,1);
    startAz = zeros(nStates,1);
    endAz = zeros(nStates,1);
    edgeLength = edges.Length_m;
    edgeType = string(edges.EdgeType);
    isTrace = edgeType(edgeID) == "TRACE";

    for e = 1:nEdges
        x = edges.XGeom{e}; y = edges.YGeom{e};
        azStart = localEndpointAzimuth(x,y,true);
        azEnd   = localEndpointAzimuth(x,y,false);
        f = 2*e - 1; r = 2*e;
        startNode(f) = edges.Node1(e); endNode(f) = edges.Node2(e);
        startNode(r) = edges.Node2(e); endNode(r) = edges.Node1(e);
        startAz(f) = azStart; endAz(f) = azEnd;
        startAz(r) = mod(azEnd + 180,360);
        endAz(r)   = mod(azStart + 180,360);
    end

    outgoing = accumarray(startNode,(1:nStates)',[height(nodes) 1], ...
        @(v){v},{[]});
    incoming = accumarray(endNode,(1:nStates)',[height(nodes) 1], ...
        @(v){v},{[]});
    srcCells = cell(height(nodes),1);
    dstCells = cell(height(nodes),1);
    nTransitions = 0;

    for node = 1:height(nodes)
        A = incoming{node}; B = outgoing{node};
        if isempty(A) || isempty(B), continue; end
        blockSize = max(1,floor(2e6 / numel(B)));
        src = cell(ceil(numel(A) / blockSize),1);
        dst = cell(size(src));
        ib = 0;
        for first = 1:blockSize:numel(A)
            ib = ib + 1;
            aa = A(first:min(first + blockSize - 1,numel(A)));
            turn = abs(mod(endAz(aa) - startAz(B)' + 180,360) - 180);
            allowed = turn <= maxTurn & (edgeID(aa) ~= edgeID(B)');
            [ia,jb] = find(allowed);
            src{ib} = aa(ia);
            dst{ib} = B(jb);
        end
        srcCells{node} = vertcat(src{:});
        dstCells{node} = vertcat(dst{:});
        nTransitions = nTransitions + numel(srcCells{node});
    end

    sourceStates = vertcat(srcCells{:});
    targetStates = vertcat(dstCells{:});

    cache.nStates = nStates;
    cache.edgeID = edgeID;
    cache.direction = direction;
    cache.startNode = startNode;
    cache.endNode = endNode;
    cache.isTrace = isTrace;
    cache.edgeLength = edgeLength;
    cache.edgeType = edgeType;
    cache.sourceStates = sourceStates;
    cache.targetStates = targetStates;
    cache.baseGraph = digraph(sourceStates,targetStates,ones(nTransitions,1),nStates);
    cache.transitionTargetInGraphOrder = cache.baseGraph.Edges.EndNodes(:,2);
end

function pairCandidates = solveEndpointPairCandidateSet( ...
    nodes,allEdges,startNode,endNode,pairIndex,physicalCompID, ...
    travelTimeScenarios,stateCache, ...
    totalObservedLength_m, ...
    assemblyContinuityTolerance_m,globalNodeProgress,globalObservedExtent_m, ...
    minimumGlobalExtentForCompletion,candidateTemplate)

    pairCandidates = repmat(candidateTemplate,0,1);

    if physicalCompID(startNode) ~= physicalCompID(endNode)
        return;
    end

    for iw = 1:numel(travelTimeScenarios)
        candidatesForScenario = solveDynamicStatePaths( ...
            startNode,endNode,travelTimeScenarios(iw),stateCache);

        for ialt = 1:numel(candidatesForScenario)
            candidate = candidatesForScenario(ialt);

            if ~candidate.isValid
                continue;
            end

            candidate.PairIndex = pairIndex;
            candidate.WeightIndex = iw;
            candidate.StartNode = startNode;
            candidate.EndNode = endNode;

            candidate = evaluateDynamicCandidate( ...
                candidate,nodes,allEdges,totalObservedLength_m, ...
                assemblyContinuityTolerance_m);

            candidate.GlobalExtentCoverage = min(1,abs( ...
                globalNodeProgress(endNode) - globalNodeProgress(startNode)) / ...
                max(globalObservedExtent_m,eps));

            candidate.ReachesGlobalEndpoints = ...
                candidate.GlobalExtentCoverage >= minimumGlobalExtentForCompletion;

            candidate = orderfields(candidate,candidateTemplate);
            pairCandidates(end+1,1) = candidate; %#ok<AGROW>
        end
    end
end

function candidates = solveDynamicStatePaths(startNode,endNode,W,cache)

    candidates = repmat(emptyCandidate(),0,1);

    nStates = cache.nStates;
    stateCost = cache.edgeLength(cache.edgeID) ./ max(W.offTraceSpeed,eps);
    stateCost(cache.isTrace) = ...
        cache.edgeLength(cache.edgeID(cache.isTrace)) ./ max(W.traceSpeed,eps);

    startStates = find(cache.startNode == startNode & cache.isTrace);
    endStates   = find(cache.endNode == endNode & cache.isTrace);
    if isempty(startStates) || isempty(endStates)
        return;
    end

    G = cache.baseGraph;
    G.Edges.Weight = stateCost(cache.transitionTargetInGraphOrder);
    source = nStates + 1;
    sink   = nStates + 2;
    G = addnode(G,2);
    G = addedge(G,repmat(source,numel(startStates),1), ...
        startStates,stateCost(startStates));
    G = addedge(G,endStates,repmat(sink,numel(endStates),1), ...
        zeros(numel(endStates),1));

    [pathNodes,pathCost] = shortestpath(G,source,sink,'Method','positive');
    if numel(pathNodes) < 3
        return;
    end

    firstCandidate = statePathToCandidate(pathNodes,pathCost,cache);
    if ~firstCandidate.isValid
        return;
    end

    candidates(1,1) = firstCandidate;
end

function candidate = statePathToCandidate(pathNodes,pathCost,cache)

    candidate = emptyCandidate();
    if numel(pathNodes) < 3
        return;
    end

    states = pathNodes(2:end-1);
    if isempty(states)
        return;
    end

    edgeIDs = cache.edgeID(states);
    if numel(unique(edgeIDs)) < numel(edgeIDs)
        return;
    end

    usedTypes = cache.edgeType(edgeIDs);
    if isempty(usedTypes) || usedTypes(1) ~= "TRACE" || ...
            usedTypes(end) ~= "TRACE" || ~any(usedTypes == "TRACE")
        return;
    end

    candidate.isValid = true;
    candidate.PathCost = pathCost;
    candidate.DirectedEdgeStates = [edgeIDs(:),cache.direction(states(:))];
end

function az = localEndpointAzimuth(x,y,isStart)
    if numel(x) < 2
        az = NaN;
        return;
    end

    if isStart
        i1 = 1; i2 = 2;
    else
        i1 = numel(x) - 1; i2 = numel(x);
    end

    az = mod(atan2d(x(i2) - x(i1),y(i2) - y(i1)),360);
end

function [origin,axisVector,nodeProgress,observedExtent] = ...
    computeGlobalEndpointProgress(original,nodes)

    X = [];
    Y = [];

    for i = 1:numel(original)
        X = [X;original(i).x(:)]; %#ok<AGROW>
        Y = [Y;original(i).y(:)]; %#ok<AGROW>
    end

    origin = [mean(X,'omitnan') mean(Y,'omitnan')];
    centred = [X - origin(1),Y - origin(2)];

    covarianceMatrix = cov(centred,1);
    [V,D] = eig(covarianceMatrix);
    [~,idx] = max(diag(D));
    axisVector = V(:,idx)';
    axisVector = axisVector / max(hypot(axisVector(1),axisVector(2)),eps);

    observedProgress = centred * axisVector';
    observedExtent = max(observedProgress) - min(observedProgress);

    nodeProgress = ...
        (nodes.X_m - origin(1))*axisVector(1) + ...
        (nodes.Y_m - origin(2))*axisVector(2);
end

function candidate = emptyCandidate()
    candidate = struct( ...
        'isValid',false, ...
        'CandidateID',NaN, ...
        'CandidateRank',NaN, ...
        'Selected',false, ...
        'ParetoOptimal',false, ...
        'ParetoFrontRank',NaN, ...
        'ParetoDominatedBy',NaN, ...
        'PathCost',Inf, ...
        'DirectedEdgeStates',zeros(0,2), ...
        'PairIndex',NaN, ...
        'WeightIndex',NaN, ...
        'StartNode',NaN, ...
        'EndNode',NaN, ...
        'Coverage',NaN, ...
        'GlobalExtentCoverage',NaN, ...
        'ReachesGlobalEndpoints',false, ...
        'NumberTraceEdges',NaN, ...
        'NumberJunctionEdges',NaN, ...
        'NumberArtificialGaps',NaN, ...
        'MaximumGap_m',NaN, ...
        'MeanGap_m',NaN, ...
        'TotalGap_m',NaN, ...
        'FiniteJunctionCount',NaN, ...
        'FiniteJunctionLength_m',NaN, ...
        'MeanTurn_deg',NaN, ...
        'BacktrackingFraction',NaN);
end

function candidate = evaluateDynamicCandidate( ...
    candidate,nodes,edges,totalObservedLength,continuityTolerance_m)

    states = candidate.DirectedEdgeStates;
    edgeIDs = states(:,1);
    directions = states(:,2);

    isTrace = edges.EdgeType(edgeIDs) == "TRACE";
    isObservedTrace = isTrace & edges.IsObservedTrace(edgeIDs);
    isJunction = edges.EdgeType(edgeIDs) == "JUNCTION";
    isGap = edges.EdgeType(edgeIDs) == "GAP";

    traceLength = sum(edges.Length_m(edgeIDs(isObservedTrace)));

    candidate.Coverage = min(traceLength / max(totalObservedLength,eps),1);
    candidate.NumberTraceEdges = sum(isObservedTrace);
    candidate.NumberJunctionEdges = sum(isJunction);

    finiteJunction = isJunction & ...
        edges.Length_m(edgeIDs) > continuityTolerance_m;
    candidate.FiniteJunctionCount = sum(finiteJunction);
    candidate.FiniteJunctionLength_m = ...
        sum(edges.Length_m(edgeIDs(finiteJunction)));
    inferredMask = isGap | finiteJunction;
    candidate.NumberArtificialGaps = sum(inferredMask);
    inferredLengths = edges.Length_m(edgeIDs(inferredMask));

    if isempty(inferredLengths)
        candidate.MaximumGap_m = 0;
        candidate.MeanGap_m = 0;
        candidate.TotalGap_m = 0;
    else
        candidate.MaximumGap_m = max(inferredLengths);
        candidate.MeanGap_m = mean(inferredLengths);
        candidate.TotalGap_m = sum(inferredLengths);
    end

    turns = [];
    backwardLength = 0;

    globalVec = [nodes.X_m(candidate.EndNode) - nodes.X_m(candidate.StartNode), ...
                 nodes.Y_m(candidate.EndNode) - nodes.Y_m(candidate.StartNode)];
    globalUnit = globalVec / max(hypot(globalVec(1),globalVec(2)),eps);

    for i = 1:numel(edgeIDs)
        [x,y,startNode,endNode] = orientedEdgeGeometry( ...
            edges,edgeIDs(i),directions(i));

        v = [nodes.X_m(endNode) - nodes.X_m(startNode), ...
             nodes.Y_m(endNode) - nodes.Y_m(startNode)];
        v = v / max(hypot(v(1),v(2)),eps);

        if dot(v,globalUnit) < 0 && isObservedTrace(i)
            backwardLength = backwardLength + edges.Length_m(edgeIDs(i));
        end

        if i < numel(edgeIDs)
            [xn,yn,~,~] = orientedEdgeGeometry( ...
                edges,edgeIDs(i+1),directions(i+1));
            az1 = localEndpointAzimuth(x,y,false);
            az2 = localEndpointAzimuth(xn,yn,true);
            turns(end+1,1) = angularDifference(az1,az2); %#ok<AGROW>
        end
    end

    if isempty(turns)
        candidate.MeanTurn_deg = 0;
    else
        candidate.MeanTurn_deg = mean(turns);
    end

    candidate.BacktrackingFraction = backwardLength / max(traceLength,eps);
end

function [x,y,startNode,endNode] = orientedEdgeGeometry(edges,e,direction)
    if direction == 1
        x = edges.XGeom{e};
        y = edges.YGeom{e};
        startNode = edges.Node1(e);
        endNode = edges.Node2(e);
    else
        x = flipud(edges.XGeom{e});
        y = flipud(edges.YGeom{e});
        startNode = edges.Node2(e);
        endNode = edges.Node1(e);
    end
end

function d = angularDifference(a,b)
    d = abs(mod(a - b + 180,360) - 180);
end

function candidates = removeDuplicateDynamicCandidates(candidates)
    candidates = candidates(:);
    keys = strings(numel(candidates),1);

    for i = 1:numel(candidates)
        S = candidates(i).DirectedEdgeStates;
        token = strings(size(S,1),1);
        for j = 1:size(S,1)
            token(j) = string(S(j,1)) + "_" + string(S(j,2));
        end
        keys(i) = strjoin(token,"-");
    end

    [~,ia] = unique(keys,'stable');
    candidates = candidates(ia);
end

function [candidates,summary] = annotateParetoCandidates( ...
    candidates,minimumGlobalExtentForCompletion)

    candidates = candidates(:);
    n = numel(candidates);

    for i = 1:n
        candidates(i).CandidateID = i;
        candidates(i).ParetoOptimal = false;
        candidates(i).ParetoFrontRank = NaN;
        candidates(i).ParetoDominatedBy = NaN;
    end

    eligible = [candidates.GlobalExtentCoverage]' >= ...
        minimumGlobalExtentForCompletion;
    if ~any(eligible)
        maxExtent = max([candidates.GlobalExtentCoverage]);
        eligible = [candidates.GlobalExtentCoverage]' >= maxExtent;
    end

    remaining = find(eligible);
    frontRank = 0;
    while ~isempty(remaining)
        frontRank = frontRank + 1;
        isFront = true(numel(remaining),1);

        for i = 1:numel(remaining)
            candidateI = remaining(i);
            for j = 1:numel(remaining)
                candidateJ = remaining(j);
                if candidateI == candidateJ
                    continue;
                end
                if dominatesCandidate(candidates(candidateJ), ...
                        candidates(candidateI))
                    isFront(i) = false;
                    break;
                end
            end
        end

        front = remaining(isFront);
        for i = 1:numel(front)
            candidates(front(i)).ParetoFrontRank = frontRank;
            candidates(front(i)).ParetoOptimal = frontRank == 1;
        end
        remaining = remaining(~isFront);
    end

    eligibleIDs = find(eligible);
    for i = 1:n
        if candidates(i).ParetoOptimal
            continue;
        end
        dominators = eligibleIDs(arrayfun(@(j) ...
            dominatesCandidate(candidates(j),candidates(i)), ...
            eligibleIDs));
        if ~isempty(dominators)
            candidates(i).ParetoDominatedBy = candidates(dominators(1)).CandidateID;
        end
    end

    summary = struct( ...
        'NCandidates',n, ...
        'NCompleteCandidates',nnz(eligible), ...
        'NParetoOptimal',nnz([candidates.ParetoOptimal]));
end

function tf = dominatesCandidate(a,b)
    valuesA = [a.Coverage, ...
        -a.NumberArtificialGaps, ...
        -a.MaximumGap_m, ...
        -a.TotalGap_m, ...
        -a.MeanTurn_deg, ...
        -a.BacktrackingFraction, ...
        -a.PathCost];
    valuesB = [b.Coverage, ...
        -b.NumberArtificialGaps, ...
        -b.MaximumGap_m, ...
        -b.TotalGap_m, ...
        -b.MeanTurn_deg, ...
        -b.BacktrackingFraction, ...
        -b.PathCost];

    noWorse = all(valuesA >= valuesB);
    strictlyBetter = any(valuesA > valuesB);
    tf = noWorse && strictlyBetter;
end

function [selectedIndex,logText,candidates] = ...
    selectCandidateLexicographically(candidates,S)

    candidates = candidates(:);
    n = numel(candidates);

    for i = 1:n
        candidates(i).CandidateID = i;
    end

    active = (1:n)';
    logText = strings(0,1);

    completeMask = [candidates(active).GlobalExtentCoverage]' >= ...
        S.minimumGlobalExtentForCompletion;

    if any(completeMask)
        active = active(completeMask);
        logText(end+1) = sprintf( ...
            ['1 Global completion: retained %d candidates with ', ...
             'extent >= %.3f.'], ...
            numel(active),S.minimumGlobalExtentForCompletion);
    else
        values = [candidates(active).GlobalExtentCoverage]';
        target = max(values);
        active = active(values >= target - S.globalExtentTolerance);
        logText(end+1) = sprintf( ...
            ['1 Global completion: no complete candidate; max extent ', ...
             '%.5f, tolerance %.5f, remaining %d.'], ...
            target,S.globalExtentTolerance,numel(active));
    end

    values = [candidates(active).GlobalExtentCoverage]';
    target = max(values);
    active = active(values >= target - S.globalExtentTolerance);
    logText(end+1) = sprintf( ...
        '2 Global extent: max %.5f, tolerance %.5f, remaining %d.', ...
        target,S.globalExtentTolerance,numel(active));

    values = [candidates(active).Coverage]';
    target = max(values);
    active = active(values >= target - S.coverageTolerance);
    logText(end+1) = sprintf( ...
        '3 Trace coverage: max %.5f, tolerance %.5f, remaining %d.', ...
        target,S.coverageTolerance,numel(active));

    values = [candidates(active).NumberArtificialGaps]';
    target = min(values);
    active = active(values <= target + S.nGapTolerance);
    logText(end+1) = sprintf( ...
        '4 Number of gaps: min %d, remaining %d.',target,numel(active));

    values = [candidates(active).MaximumGap_m]';
    target = min(values);
    active = active(values <= target + S.maxGapTolerance_m);
    logText(end+1) = sprintf( ...
        '5 Maximum gap: min %.2f m, remaining %d.',target,numel(active));

    values = [candidates(active).TotalGap_m]';
    target = min(values);
    active = active(values <= target + S.totalGapTolerance_m);
    logText(end+1) = sprintf( ...
        '6 Total gap: min %.2f m, remaining %d.',target,numel(active));

    values = [candidates(active).MeanTurn_deg]';
    target = min(values);
    active = active(values <= target + S.meanTurnTolerance);
    logText(end+1) = sprintf( ...
        '7 Mean turn: min %.3f deg, remaining %d.',target,numel(active));

    values = [candidates(active).BacktrackingFraction]';
    target = min(values);
    active = active(values <= target + S.backtrackTolerance);
    logText(end+1) = sprintf( ...
        '8 Backtracking: min %.7f, remaining %d.',target,numel(active));

    values = [candidates(active).PathCost]';
    target = min(values);
    active = active(values <= target + S.pathCostTolerance);
    logText(end+1) = sprintf( ...
        '9 Travel time: min %.6f, remaining %d.',target,numel(active));

    selectedIndex = active(1);

    sortTable = table( ...
        -[candidates.GlobalExtentCoverage]', ...
        -[candidates.Coverage]', ...
        [candidates.NumberArtificialGaps]', ...
        [candidates.MaximumGap_m]', ...
        [candidates.TotalGap_m]', ...
        [candidates.MeanTurn_deg]', ...
        [candidates.BacktrackingFraction]', ...
        [candidates.PathCost]', ...
        (1:n)', ...
        'VariableNames',{'NegGlobalExtent','NegCoverage','NGap', ...
        'MaximumGap','TotalGap','MeanTurn','Backtracking', ...
        'PathCost','OriginalIndex'});

    sortTable = sortrows(sortTable, ...
        {'NegGlobalExtent','NegCoverage','NGap','MaximumGap', ...
        'TotalGap','MeanTurn','Backtracking','PathCost'}, ...
        {'ascend','ascend','ascend','ascend','ascend','ascend', ...
         'ascend','ascend'});

    for r = 1:height(sortTable)
        candidates(sortTable.OriginalIndex(r)).CandidateRank = r;
    end

    candidates(selectedIndex).Selected = true;
    logText(end+1) = sprintf('Selected candidate ID %d.', ...
        candidates(selectedIndex).CandidateID);
end

function [edges,statesOut,nConverted] = convertSelectedJunctionsToGaps( ...
    edges,statesIn,tolerance_m)

    statesOut = statesIn;
    nConverted = 0;

    if isempty(statesIn)
        return;
    end

    for i = 1:size(statesIn,1)
        e = statesIn(i,1);

        if edges.EdgeType(e) ~= "JUNCTION"
            continue;
        end

        if edges.Length_m(e) <= tolerance_m
            continue;
        end

        newEdgeID = height(edges) + 1;
        newRow = edges(e,:);
        newRow.EdgeID = newEdgeID;
        newRow.EdgeType = "GAP";

        edges = [edges;newRow]; %#ok<AGROW>
        statesOut(i,1) = newEdgeID;
        nConverted = nConverted + 1;
    end
end

function [edges,statesOut,nInserted] = insertMissingAssemblyGaps( ...
    nodes,edges,statesIn,tolerance_m)

    %#ok<INUSD> nodes retained for interface clarity.
    if isempty(statesIn) || size(statesIn,1) < 2
        statesOut = statesIn;
        nInserted = 0;
        return;
    end

    statesOut = zeros(0,2);
    nInserted = 0;

    for i = 1:size(statesIn,1)
        currentState = statesIn(i,:);
        statesOut(end+1,:) = currentState; %#ok<AGROW>

        if i == size(statesIn,1)
            continue;
        end

        e1 = currentState(1);
        d1 = currentState(2);
        e2 = statesIn(i+1,1);
        d2 = statesIn(i+1,2);

        [x1,y1,~,endNode1] = orientedEdgeGeometry(edges,e1,d1);
        [x2,y2,startNode2,~] = orientedEdgeGeometry(edges,e2,d2);

        if isempty(x1) || isempty(x2)
            continue;
        end

        joinDistance_m = hypot(x1(end) - x2(1),y1(end) - y2(1));
        if joinDistance_m <= tolerance_m
            continue;
        end

        newEdgeID = height(edges) + 1;
        newRow = edges(1,:);
        newRow.EdgeID = newEdgeID;
        newRow.Node1 = endNode1;
        newRow.Node2 = startNode2;
        newRow.EdgeType = "GAP";
        newRow.Length_m = joinDistance_m;
        newRow.OriginalPartIndex = NaN;
        newRow.IdS = NaN;
        newRow.StartAlong_m = NaN;
        newRow.EndAlong_m = NaN;
        newRow.IsObservedTrace = false;
        newRow.XGeom = {[x1(end);x2(1)]};
        newRow.YGeom = {[y1(end);y2(1)]};

        edges = [edges;newRow]; %#ok<AGROW>
        statesOut(end+1,:) = [newEdgeID 1]; %#ok<AGROW>
        nInserted = nInserted + 1;
    end
end

function BSR = assembleDynamicBSR( ...
    nodes,edges,states,lon0,lat0,isGeographic)

    %#ok<INUSD> nodes retained for interface clarity.
    if nargin < 6
        isGeographic = true;
    end

    X = [];
    Y = [];
    EdgeID = [];
    EdgeType = strings(0,1);
    OriginalPartIndex = [];
    IdS = [];
    IsObservedTrace = false(0,1);
    IsGapVertex = false(0,1);

    IsImplicitJoinVertex = false(0,1);
    ImplicitJoinAtVertex_m = zeros(0,1);
    AfterPathOrder = zeros(0,1);
    FromEdgeID = zeros(0,1);
    ToEdgeID = zeros(0,1);
    FromX_m = zeros(0,1);
    FromY_m = zeros(0,1);
    ToX_m = zeros(0,1);
    ToY_m = zeros(0,1);
    JoinLength_m = zeros(0,1);

    minimumGapOutputStep_m = 10;
    maximumGapOutputStep_m = 100;

    traceVertexSteps = zeros(0,1);

    for iState = 1:size(states,1)
        eState = states(iState,1);
        dState = states(iState,2);

        if edges.EdgeType(eState) ~= "TRACE"
            continue;
        end

        [xt,yt,~,~] = orientedEdgeGeometry(edges,eState,dState);
        ds = hypot(diff(xt),diff(yt));
        ds = ds(isfinite(ds) & ds > 0);
        traceVertexSteps = [traceVertexSteps;ds(:)]; %#ok<AGROW>
    end

    if isempty(traceVertexSteps)
        gapOutputStep_m = maximumGapOutputStep_m;
    else
        gapOutputStep_m = median(traceVertexSteps);
        gapOutputStep_m = max(minimumGapOutputStep_m, ...
            min(maximumGapOutputStep_m,gapOutputStep_m));
    end

    for i = 1:size(states,1)
        e = states(i,1);
        direction = states(i,2);
        [x,y,~,~] = orientedEdgeGeometry(edges,e,direction);

        if edges.EdgeType(e) == "GAP" && numel(x) >= 2
            gapLength_m = sum(hypot(diff(x),diff(y)));
            nGapSegments = max(1,ceil(gapLength_m / gapOutputStep_m));

            if nGapSegments > 1
                cumulativeGap = [0;cumsum(hypot(diff(x),diff(y)))];
                queryGap = linspace(0,cumulativeGap(end), ...
                    nGapSegments + 1)';

                [cumulativeGapUnique,ia] = unique(cumulativeGap,'stable');
                xUnique = x(ia);
                yUnique = y(ia);

                if numel(cumulativeGapUnique) >= 2
                    x = interp1(cumulativeGapUnique,xUnique,queryGap,'linear');
                    y = interp1(cumulativeGapUnique,yUnique,queryGap,'linear');
                end
            end
        end

        joinAtCurrentEdge = false(numel(x),1);
        joinDistanceAtCurrentEdge = zeros(numel(x),1);
        if isempty(X)
            use = 1:numel(x);
        else
            joinDistance = hypot(X(end) - x(1),Y(end) - y(1));
            if joinDistance < 1e-6
                use = 2:numel(x);
            else
                use = 1:numel(x);
                joinAtCurrentEdge(1) = true;
                joinDistanceAtCurrentEdge(1) = joinDistance;
                AfterPathOrder(end+1,1) = i - 1; %#ok<AGROW>
                FromEdgeID(end+1,1) = states(i-1,1); %#ok<AGROW>
                ToEdgeID(end+1,1) = e; %#ok<AGROW>
                FromX_m(end+1,1) = X(end); %#ok<AGROW>
                FromY_m(end+1,1) = Y(end); %#ok<AGROW>
                ToX_m(end+1,1) = x(1); %#ok<AGROW>
                ToY_m(end+1,1) = y(1); %#ok<AGROW>
                JoinLength_m(end+1,1) = joinDistance; %#ok<AGROW>
            end
        end

        X = [X;x(use)]; %#ok<AGROW>
        Y = [Y;y(use)]; %#ok<AGROW>
        EdgeID = [EdgeID;repmat(e,numel(use),1)]; %#ok<AGROW>
        EdgeType = [EdgeType;repmat(edges.EdgeType(e),numel(use),1)]; %#ok<AGROW>
        OriginalPartIndex = [OriginalPartIndex; ...
            repmat(edges.OriginalPartIndex(e),numel(use),1)]; %#ok<AGROW>
        IdS = [IdS;repmat(edges.IdS(e),numel(use),1)]; %#ok<AGROW>
        IsObservedTrace = [IsObservedTrace; ...
            repmat(edges.EdgeType(e) == "TRACE" && ...
                   edges.IsObservedTrace(e),numel(use),1)]; %#ok<AGROW>
        IsGapVertex = [IsGapVertex; ...
            repmat(edges.EdgeType(e) ~= "TRACE" || ...
                   (edges.EdgeType(e) == "TRACE" && ...
                    ~edges.IsObservedTrace(e)),numel(use),1)]; %#ok<AGROW>
        IsImplicitJoinVertex = [IsImplicitJoinVertex; ...
            joinAtCurrentEdge(use)]; %#ok<AGROW>
        ImplicitJoinAtVertex_m = [ImplicitJoinAtVertex_m; ...
            joinDistanceAtCurrentEdge(use)]; %#ok<AGROW>
    end

    segmentLength = hypot(diff(X),diff(Y));
    segmentIsConnector = logical(IsGapVertex(2:end));
    segmentIsImplicitJoin = logical(IsImplicitJoinVertex(2:end));
    segmentTraceOnly = segmentLength;
    segmentTraceOnly(segmentIsConnector | segmentIsImplicitJoin) = 0;

    CumWithGaps = [0;cumsum(segmentLength)];
    CumTraceOnly = [0;cumsum(segmentTraceOnly)];

    LengthWithGaps = CumWithGaps(end);
    TraceLength = CumTraceOnly(end);

    CumUsed = CumWithGaps;
    LengthUsed = LengthWithGaps;

    if isGeographic
        [lon,lat] = local2lonlat(X,Y,lon0,lat0);
    else
        lon = nan(size(X));
        lat = nan(size(Y));
    end

    BSR = struct();
    BSR.X = X;
    BSR.Y = Y;
    BSR.Lon = lon;
    BSR.Lat = lat;
    BSR.EdgeID = EdgeID;
    BSR.EdgeType = EdgeType;
    BSR.OriginalPartIndex = OriginalPartIndex;
    BSR.IdS = IdS;
    BSR.IsObservedTrace = IsObservedTrace;
    BSR.CumDistanceTraceOnly_m = CumTraceOnly;
    BSR.CumDistanceUsed_m = CumUsed;
    BSR.LengthWithGaps_m = LengthWithGaps;
    BSR.TraceLength_m = TraceLength;
    BSR.TotalLengthUsed_m = LengthUsed;
    BSR.XoverL_TraceOnly = CumTraceOnly / max(TraceLength,eps);
    BSR.XoverL = CumUsed / max(LengthUsed,eps);
    BSR.GapOutputStep_m = gapOutputStep_m;

    selectedEdgeIDs = states(:,1);
    selectedTypes = edges.EdgeType(selectedEdgeIDs);
    selectedObs = edges.IsObservedTrace(selectedEdgeIDs);
    traceEdgeMask = selectedTypes == "TRACE" & selectedObs;
    syntheticTraceEdgeMask = selectedTypes == "TRACE" & ~selectedObs;
    explicitGapEdgeMask = selectedTypes == "GAP";
    residualJunctionEdgeMask = selectedTypes == "JUNCTION";

    BSR.GraphPathLength_m = sum(edges.Length_m(selectedEdgeIDs));
    BSR.GraphTraceLength_m = ...
        sum(edges.Length_m(selectedEdgeIDs(traceEdgeMask)));
    BSR.GraphSyntheticTraceLength_m = ...
        sum(edges.Length_m(selectedEdgeIDs(syntheticTraceEdgeMask)));
    BSR.GraphExplicitGapLength_m = ...
        sum(edges.Length_m(selectedEdgeIDs(explicitGapEdgeMask)));
    BSR.GraphResidualJunctionLength_m = ...
        sum(edges.Length_m(selectedEdgeIDs(residualJunctionEdgeMask)));
    BSR.GraphNonTraceLength_m = ...
        BSR.GraphPathLength_m - BSR.GraphTraceLength_m;

    BSR.ImplicitJoinCount = numel(JoinLength_m);
    BSR.ImplicitJoinLength_m = sum(JoinLength_m);
    if isempty(JoinLength_m)
        BSR.MaximumImplicitJoin_m = 0;
    else
        BSR.MaximumImplicitJoin_m = max(JoinLength_m);
    end
    BSR.ExportedInferredLength_m = ...
        BSR.LengthWithGaps_m - BSR.TraceLength_m;
    BSR.LengthBalanceResidual_m = BSR.LengthWithGaps_m - ...
        (BSR.GraphPathLength_m + BSR.ImplicitJoinLength_m);
    BSR.TraceLengthBalanceResidual_m = ...
        BSR.TraceLength_m - BSR.GraphTraceLength_m;
    BSR.IsImplicitJoinVertex = IsImplicitJoinVertex;
    BSR.ImplicitJoinAtVertex_m = ImplicitJoinAtVertex_m;
    BSR.ImplicitJoinTable = table( ...
        AfterPathOrder,FromEdgeID,ToEdgeID,FromX_m,FromY_m, ...
        ToX_m,ToY_m,JoinLength_m, ...
        'VariableNames',{'AfterPathOrder','FromEdgeID','ToEdgeID', ...
        'FromX_m','FromY_m','ToX_m','ToY_m','Length_m'});
end

function T = buildSelectedEdgeTable(eventID,best,edges)

    S = best.DirectedEdgeStates;
    n = size(S,1);

    EdgeID = S(:,1);
    Direction = S(:,2);

    T = table( ...
        repmat(eventID,n,1), ...
        (1:n)', ...
        EdgeID,Direction, ...
        edges.Node1(EdgeID),edges.Node2(EdgeID), ...
        edges.EdgeType(EdgeID),edges.Length_m(EdgeID), ...
        edges.IsObservedTrace(EdgeID), ...
        edges.OriginalPartIndex(EdgeID),edges.IdS(EdgeID), ...
        edges.StartAlong_m(EdgeID),edges.EndAlong_m(EdgeID), ...
        'VariableNames',{'IdE','PathOrder','EdgeID','Direction', ...
        'Node1','Node2','EdgeType','Length_m','IsObservedTrace', ...
        'OriginalPartIndex', ...
        'IdS','StartAlong_m','EndAlong_m'});
end

function T = candidatesToDynamicTable(C,eventID)

    C = C(:);
    n = numel(C);

    T = table( ...
        repmat(eventID,n,1), ...
        [C.CandidateID]',[C.CandidateRank]',[C.Selected]', ...
        [C.ParetoOptimal]',[C.ParetoFrontRank]',[C.ParetoDominatedBy]', ...
        [C.PairIndex]',[C.WeightIndex]',[C.StartNode]',[C.EndNode]', ...
        reshape(arrayfun(@(s)size(s.DirectedEdgeStates,1),C),[],1), ...
        [C.NumberTraceEdges]',[C.NumberJunctionEdges]', ...
        [C.GlobalExtentCoverage]',[C.ReachesGlobalEndpoints]', ...
        [C.Coverage]', ...
        [C.NumberArtificialGaps]',[C.MaximumGap_m]', ...
        [C.MeanGap_m]',[C.TotalGap_m]', ...
        [C.FiniteJunctionCount]',[C.FiniteJunctionLength_m]', ...
        [C.MeanTurn_deg]', ...
        [C.BacktrackingFraction]',[C.PathCost]', ...
        'VariableNames',{'IdE','CandidateID','CandidateRank','Selected', ...
        'ParetoOptimal','ParetoFrontRank','ParetoDominatedBy', ...
        'PairIndex','WeightIndex','StartNode','EndNode','NEdges', ...
        'NTraceEdges','NJunctionEdges','GlobalExtentCoverage', ...
        'ReachesGlobalEndpoints','Coverage','NumberArtificialGaps','MaximumGap_m', ...
        'MeanGap_m','TotalGap_m', ...
        'FiniteJunctionCount','FiniteJunctionLength_m', ...
        'MeanTurn_deg','BacktrackingFraction','PathCost'});

    T = sortrows(T,'CandidateRank','ascend');
end

function writeSelectionExplanation(filename,eventTag,best,selectionLog)

    fid = fopen(filename,'w');

    if fid < 0
        warning('Cannot write %s',filename);
        return;
    end

    cleaner = onCleanup(@()fclose(fid)); %#ok<NASGU>

    fprintf(fid,'BACKBONE SURFACE RUPTURE - EVENT %s\n',eventTag);
    fprintf(fid,'============================================================\n\n');
    fprintf(fid,'LEXICOGRAPHIC SELECTION ORDER\n');
    fprintf(fid,'1 maximum global endpoint extent\n');
    fprintf(fid,'2 maximum trace coverage\n');
    fprintf(fid,'3 minimum number of finite artificial connections\n');
    fprintf(fid,'4 minimum maximum finite connection length\n');
    fprintf(fid,'5 minimum total finite connection length\n');
    fprintf(fid,'  (GAP plus JUNCTION longer than final continuity tolerance)\n');
    fprintf(fid,'6 minimum mean turn\n');
    fprintf(fid,'7 minimum backtracking\n');
    fprintf(fid,'8 minimum travel time\n\n');

    fprintf(fid,'SELECTION LOG\n');
    selectionLog = string(selectionLog(:));
    for i = 1:numel(selectionLog)
        if ismissing(selectionLog(i))
            warning('BSR:MissingSelectionLog', ...
                'Event %s: selection log entry %d is missing.',eventTag,i);
            fprintf(fid,'%s\n','[missing selection log entry]');
        else
            fprintf(fid,'%s\n',char(selectionLog(i)));
        end
    end

    fprintf(fid,'\nSELECTED CANDIDATE\n');
    fprintf(fid,'Candidate ID: %d\n',best.CandidateID);
    fprintf(fid,'Candidate rank: %d\n',best.CandidateRank);
    fprintf(fid,'Start node: %d\n',best.StartNode);
    fprintf(fid,'End node: %d\n',best.EndNode);
    fprintf(fid,'Global extent coverage: %.6f\n',best.GlobalExtentCoverage);
    fprintf(fid,'Reaches global endpoints: %d\n',best.ReachesGlobalEndpoints);
    fprintf(fid,'Trace coverage: %.6f\n',best.Coverage);
    fprintf(fid,'Trace edges: %d\n',best.NumberTraceEdges);
    fprintf(fid,'Artificial gaps: %d\n',best.NumberArtificialGaps);
    fprintf(fid,'Maximum gap: %.2f m\n',best.MaximumGap_m);
    fprintf(fid,'Mean gap: %.2f m\n',best.MeanGap_m);
    fprintf(fid,'Total gap: %.2f m\n',best.TotalGap_m);
    fprintf(fid,'Mean turn: %.3f deg\n',best.MeanTurn_deg);
    fprintf(fid,'Backtracking: %.7f\n',best.BacktrackingFraction);
    fprintf(fid,'Travel time: %.6f\n',best.PathCost);
    if isfield(best,'FractionOnRank1')
        fprintf(fid,'Observed TRACE fraction (Eq. 5): %.6f\n',best.FractionOnRank1);
    end
    if isfield(best,'ObservationalSupport_AD')
        fprintf(fid,'Observational-support class (A-D): %s\n',best.ObservationalSupport_AD);
    end
    if isfield(best,'ReconstructionStatus')
        fprintf(fid,'Reconstruction status: %s\n',best.ReconstructionStatus);
    end
    if isfield(best,'CandidateUniqueness')
        fprintf(fid,'Candidate uniqueness: %s\n',best.CandidateUniqueness);
    end
    if isfield(best,'FailureModes')
        fprintf(fid,'Failure modes: %s\n',best.FailureModes);
    end
    if isfield(best,'LengthDecomposition') && isstruct(best.LengthDecomposition)
        ld = best.LengthDecomposition;
        fprintf(fid,'\nLENGTH ACCOUNTING (m)\n');
        fprintf(fid,'Exported BSR length: %.3f\n',ld.ExportedPolylineLength_m);
        fprintf(fid,'Observed TRACE length: %.3f\n',ld.ObservedTraceLength_m);
        fprintf(fid,'Total inferred length: %.3f\n',ld.ExportedInferredLength_m);
        fprintf(fid,'  Explicit GAP length: %.3f\n',ld.ExplicitGapLength_m);
        fprintf(fid,'  Synthetic pre-merge TRACE length: %.3f\n',ld.SyntheticPremergeTraceLength_m);
        fprintf(fid,'  Residual junction length: %.3f\n',ld.ResidualJunctionLength_m);
        fprintf(fid,'  Implicit join length: %.3f\n',ld.ImplicitJoinLength_m);
    end
end

function makeBSRDiagnosticFigure( ...
    original,nodes,edges,best,eventTag,eventDir)

    fig = figure('Visible','off','Color','w','Position',[100 100 1250 900]);
    hold on;
    axis equal;
    box on;
    grid on;

    rank1Color = [0.70 0.70 0.70];
    rank1LineWidth = 1.0;
    bsrLineWidth = 2.0;
    gapLineWidth = 1.5;

    for i = 1:numel(original)
        plot(original(i).x,original(i).y,'Color',rank1Color, ...
            'LineWidth',rank1LineWidth,'HandleVisibility','off');
    end

    states = best.DirectedEdgeStates;

    hTrace = gobjects(1);
    hSynth = gobjects(1);
    hGap = gobjects(1);
    traceDrawn = false;
    synthDrawn = false;
    gapDrawn = false;
    synthColor = [0.85 0.45 0.0];

    for i = 1:size(states,1)
        e = states(i,1);
        direction = states(i,2);
        [x,y,~,~] = orientedEdgeGeometry(edges,e,direction);

        if edges.EdgeType(e) == "TRACE" && edges.IsObservedTrace(e)
            h = plot(x,y,'k-','LineWidth',bsrLineWidth);
            if ~traceDrawn
                hTrace = h;
                traceDrawn = true;
            else
                set(h,'HandleVisibility','off');
            end
        end
    end

    hObserved = gobjects(1);
    for i = 1:numel(original)
        h = plot(original(i).x,original(i).y,'Color',rank1Color, ...
            'LineWidth',rank1LineWidth);
        if i == 1
            hObserved = h;
        else
            set(h,'HandleVisibility','off');
        end
    end

    for i = 1:size(states,1)
        e = states(i,1);
        direction = states(i,2);
        [x,y,~,~] = orientedEdgeGeometry(edges,e,direction);

        if edges.EdgeType(e) == "TRACE" && ~edges.IsObservedTrace(e)
            h = plot(x,y,'-','Color',synthColor,'LineWidth',gapLineWidth);
            if ~synthDrawn
                hSynth = h;
                synthDrawn = true;
            else
                set(h,'HandleVisibility','off');
            end
        elseif edges.EdgeType(e) == "GAP"
            h = plot(x,y,'r--','LineWidth',gapLineWidth);
            if ~gapDrawn
                hGap = h;
                gapDrawn = true;
            else
                set(h,'HandleVisibility','off');
            end
        end
    end

    hStart = scatter(nodes.X_m(best.StartNode),nodes.Y_m(best.StartNode), ...
        75,'^','filled','MarkerFaceColor',[0.2 0.7 0.2]);

    hEnd = scatter(nodes.X_m(best.EndNode),nodes.Y_m(best.EndNode), ...
        75,'v','filled','MarkerFaceColor',[0.8 0.2 0.2]);

    title(sprintf(['Event %s - Backbone Surface Rupture\n' ...
        'extent %.2f%% | TRACE %.2f%% | explicit gaps %d (max %.0f m) | ' ...
        'support %s | %s | %s'], ...
        eventTag,100*best.GlobalExtentCoverage,100*best.FractionOnRank1, ...
        best.NumberArtificialGaps,best.MaximumGap_m, ...
        best.ObservationalSupport_AD,best.ReconstructionStatus, ...
        best.CandidateUniqueness), ...
        'Interpreter','none');

    xlabel('Local X (m)');
    ylabel('Local Y (m)');

    handles = hObserved;
    labels = {'Observed principal traces'};

    if isgraphics(hTrace)
        handles(end+1) = hTrace;
        labels{end+1} = 'Backbone Surface Rupture - Observed trace segments';
    end

    if isgraphics(hSynth)
        handles(end+1) = hSynth;
        labels{end+1} = 'Backbone Surface Rupture - Synthetic pre-merge connector';
    end

    if isgraphics(hGap)
        handles(end+1) = hGap;
        labels{end+1} = 'Backbone Surface Rupture - Explicit artificial connection';
    end

    handles(end+1) = hStart;
    labels{end+1} = 'Start';
    handles(end+1) = hEnd;
    labels{end+1} = 'End';

    legend(handles,labels,'Location','bestoutside');

    exportgraphics(fig,fullfile(eventDir,sprintf('BSR_IdE_%s.png',eventTag)), ...
        'Resolution',220);
    savefig(fig,fullfile(eventDir,sprintf('BSR_IdE_%s.fig',eventTag)));
    close(fig);
end

function makeDynamicCandidateFigures( ...
    original,nodes,edges,candidates,eventTag,eventDir,nFigures)

    candidateDir = fullfile(eventDir,'CANDIDATE_FIGURES');
    if ~exist(candidateDir,'dir')
        mkdir(candidateDir);
    end

    [~,order] = sort([candidates.CandidateRank]);

    if isinf(nFigures)
        nPlot = numel(order);
    else
        nPlot = min(nFigures,numel(order));
    end

    for ii = 1:nPlot
        c = candidates(order(ii));

        fig = figure('Visible','off','Color','w','Position',[100 100 1000 800]);
        hold on;
        axis equal;
        box on;
        grid on;

        for i = 1:numel(original)
            plot(original(i).x,original(i).y,'Color',[0.82 0.82 0.82], ...
                'LineWidth',0.8);
        end

        for i = 1:size(c.DirectedEdgeStates,1)
            e = c.DirectedEdgeStates(i,1);
            d = c.DirectedEdgeStates(i,2);
            [x,y,~,~] = orientedEdgeGeometry(edges,e,d);
            if edges.EdgeType(e) == "TRACE" && edges.IsObservedTrace(e)
                plot(x,y,'k-','LineWidth',1.5);
            elseif edges.EdgeType(e) == "TRACE" && ~edges.IsObservedTrace(e)
                plot(x,y,'-','Color',[0.85 0.45 0.0],'LineWidth',1.5);
            elseif edges.EdgeType(e) == "JUNCTION" && ...
                    edges.Length_m(e) <= 1.0
                continue;
            else
                plot(x,y,'r--','LineWidth',1.5);
            end
        end

        scatter(nodes.X_m(c.StartNode),nodes.Y_m(c.StartNode),90,'^','filled');
        scatter(nodes.X_m(c.EndNode),nodes.Y_m(c.EndNode),90,'v','filled');

        title(sprintf(['Event %s | candidate rank %d | ID %d\n' ...
            'coverage %.2f%% | gaps %d | max %.0f m | turn %.1f deg'], ...
            eventTag,c.CandidateRank,c.CandidateID,100*c.Coverage, ...
            c.NumberArtificialGaps,c.MaximumGap_m,c.MeanTurn_deg), ...
            'Interpreter','none');

        xlabel('Local X (m)');
        ylabel('Local Y (m)');

        filename = sprintf('Candidate_%03d_ID_%04d_Cov_%05.1f.png', ...
            c.CandidateRank,c.CandidateID,100*c.Coverage);

        exportgraphics(fig,fullfile(candidateDir,filename),'Resolution',180);
        close(fig);
    end
end

function makeTravelTimeScenarioFigures( ...
    original,nodes,edges,candidates,scenarios,eventTag,eventDir, ...
    lon0,lat0,isGeographic,selectionSettings)

    scenarioDir = fullfile(eventDir,'TRAVEL_TIME_SCENARIOS');

    if ~exist(scenarioDir,'dir')
        mkdir(scenarioDir);
    end

    for iScenario = 1:numel(scenarios)
        idx = find([candidates.WeightIndex]' == iScenario);

        if isempty(idx)
            continue;
        end

        subset = candidates(idx);

        [localBestIndex,~,subset] = ...
            selectCandidateLexicographically(subset,selectionSettings);

        candidate = subset(localBestIndex);

        if isempty(candidate.DirectedEdgeStates)
            continue;
        end

        B = assembleDynamicBSR( ...
            nodes,edges,candidate.DirectedEdgeStates, ...
            lon0,lat0,isGeographic);

        if isempty(B.X)
            continue;
        end

        fig = figure( ...
            'Visible','off', ...
            'Color','w', ...
            'Position',[100 100 1100 850]);

        hold on;
        axis equal;
        box on;
        grid on;

        for i = 1:numel(original)
            plot(original(i).x,original(i).y, ...
                'Color',[0.80 0.80 0.80], ...
                'LineWidth',0.8);
        end

        states = candidate.DirectedEdgeStates;

        for i = 1:size(states,1)
            e = states(i,1);
            d = states(i,2);

            [x,y,~,~] = orientedEdgeGeometry(edges,e,d);

            if edges.EdgeType(e) == "TRACE" && edges.IsObservedTrace(e)
                plot(x,y,'k-','LineWidth',1.5);
            elseif edges.EdgeType(e) == "TRACE" && ~edges.IsObservedTrace(e)
                plot(x,y,'-','Color',[0.85 0.45 0.0],'LineWidth',1.5);
            elseif edges.EdgeType(e) == "JUNCTION" && ...
                    edges.Length_m(e) <= 1.0
                continue;
            else
                plot(x,y,'r--','LineWidth',1.5);
            end
        end

        scatter(nodes.X_m(candidate.StartNode), ...
            nodes.Y_m(candidate.StartNode),100,'^','filled');

        scatter(nodes.X_m(candidate.EndNode), ...
            nodes.Y_m(candidate.EndNode),100,'v','filled');

        multiplier = scenarios(iScenario).offTraceMultiplier;

        title({ ...
            sprintf('Event %s - Minimum travel-time BSR',eventTag), ...
            sprintf(['off-trace time multiplier x%d | coverage %.1f%% | ' ...
                     'gaps %d | max gap %.0f m | travel time %.0f'], ...
                multiplier,100*candidate.Coverage, ...
                candidate.NumberArtificialGaps, ...
                candidate.MaximumGap_m,candidate.PathCost)}, ...
            'Interpreter','none');

        xlabel('Local X (m)');
        ylabel('Local Y (m)');

        filename = sprintf( ...
            'BSR_IdE_%s_TravelTime_x%d.png', ...
            eventTag,multiplier);

        exportgraphics(fig,fullfile(scenarioDir,filename),'Resolution',200);

        close(fig);
    end
end

function audit = buildTraceUsageAudit( ...
    originalSource,mergedOriginal,allEdges,selectedStates, ...
    tolerance_m,nodeSnapTolerance_m)
%BUILDTRACEUSAGEAUDIT Classify every input trace feature by BSR support:
%   NOTUSED         : no selected TRACE length and no geometric contact;
%   PARTIALLY_USED  : selected TRACE length covers part of the feature;
%   COMPLETELY_USED : selected TRACE length covers the entire feature;
%   INTERSECT       : no selected TRACE length, but BSR touches the feature.

    sourceIds = [originalSource.IdS]';
    sourceIds = double(sourceIds(:));
    uniqueIds = unique(sourceIds(isfinite(sourceIds)),'stable');
    n = numel(uniqueIds);

    IdS = uniqueIds;
    OriginalPartIndices = strings(n,1);
    NOriginalParts = zeros(n,1);
    OriginalLength_m = zeros(n,1);
    BSRTraceLength_m = zeros(n,1);
    BSRTraceFraction = zeros(n,1);
    NBSRTraceEdges = zeros(n,1);
    NIntersectionPoints = zeros(n,1);
    IntersectionX_m = strings(n,1);
    IntersectionY_m = strings(n,1);
    HasCollinearOverlap = false(n,1);
    UsageClass = repmat("NOTUSED",n,1);

    selectedEdgeIDs = selectedStates(:,1);
    selectedEdgeIDs = selectedEdgeIDs(:);

    selectedTypes = allEdges.EdgeType(selectedEdgeIDs);
    selectedTrace = selectedTypes == "TRACE" & ...
        allEdges.IsObservedTrace(selectedEdgeIDs);
    selectedTraceIDs = selectedEdgeIDs(selectedTrace);

    bsrIndex = buildTraceSegmentIndex(allEdges,selectedTraceIDs);

    sourcePartTraceLength_m = zeros(numel(originalSource),1);
    sourcePartTraceEdges = zeros(numel(originalSource),1);

    for ie = 1:numel(selectedTraceIDs)
        e = selectedTraceIDs(ie);
        mergedIndex = allEdges.OriginalPartIndex(e);
        if ~isfinite(mergedIndex) || mergedIndex < 1 || ...
                mergedIndex > numel(mergedOriginal)
            continue;
        end
        mergedIndex = round(mergedIndex);
        if ~isfield(mergedOriginal(mergedIndex),'SourcePartIntervals') || ...
                isempty(mergedOriginal(mergedIndex).SourcePartIntervals)
            continue;
        end

        edgeStart = min(allEdges.StartAlong_m(e),allEdges.EndAlong_m(e));
        edgeEnd = max(allEdges.StartAlong_m(e),allEdges.EndAlong_m(e));
        intervals = mergedOriginal(mergedIndex).SourcePartIntervals;

        for ir = 1:size(intervals,1)
            sourceIndex = round(intervals(ir,1));
            if sourceIndex < 1 || sourceIndex > numel(originalSource)
                continue;
            end
            overlapLength = max(0,min(edgeEnd,intervals(ir,3)) - ...
                max(edgeStart,intervals(ir,2)));
            if overlapLength > 0
                sourcePartTraceLength_m(sourceIndex) = ...
                    sourcePartTraceLength_m(sourceIndex) + overlapLength;
                sourcePartTraceEdges(sourceIndex) = ...
                    sourcePartTraceEdges(sourceIndex) + 1;
            end
        end
    end

    usedLengthTolerance_m = max(1,nodeSnapTolerance_m);

    for i = 1:n
        id = uniqueIds(i);
        partMask = sourceIds == id;
        partRows = find(partMask);

        NOriginalParts(i) = numel(partRows);
        OriginalLength_m(i) = sum([originalSource(partRows).length_m]);
        OriginalPartIndices(i) = strjoin(compose('%.0f',partRows),',');

        NBSRTraceEdges(i) = sum(sourcePartTraceEdges(partRows));
        BSRTraceLength_m(i) = sum(sourcePartTraceLength_m(partRows));
        BSRTraceFraction(i) = BSRTraceLength_m(i) / ...
            max(OriginalLength_m(i),eps);

        contactPoints = zeros(0,2);
        hasOverlap = false;
        for ip = 1:numel(partRows)
            p = originalSource(partRows(ip));
            [points,overlap] = indexedPolylineIntersectionPoints( ...
                p.x,p.y,bsrIndex,tolerance_m);
            if ~isempty(points)
                contactPoints = appendUniquePoints( ...
                    contactPoints,points,tolerance_m);
            end
            hasOverlap = hasOverlap || overlap;
        end

        NIntersectionPoints(i) = size(contactPoints,1);
        HasCollinearOverlap(i) = hasOverlap;

        if BSRTraceLength_m(i) <= usedLengthTolerance_m
            if NIntersectionPoints(i) > 0 || hasOverlap
                UsageClass(i) = "INTERSECT";
            else
                UsageClass(i) = "NOTUSED";
            end
        elseif BSRTraceFraction(i) >= 0.99 || ...
                BSRTraceLength_m(i) >= ...
                    OriginalLength_m(i) - usedLengthTolerance_m
            UsageClass(i) = "COMPLETELY_USED";
        else
            UsageClass(i) = "PARTIALLY_USED";
        end

        if ~isempty(contactPoints)
            IntersectionX_m(i) = strjoin( ...
                compose('%.3f',contactPoints(:,1)),';');
            IntersectionY_m(i) = strjoin( ...
                compose('%.3f',contactPoints(:,2)),';');
        end
    end

    audit = table(IdS,OriginalPartIndices,NOriginalParts, ...
        OriginalLength_m,BSRTraceLength_m,BSRTraceFraction, ...
        NBSRTraceEdges,NIntersectionPoints,IntersectionX_m, ...
        IntersectionY_m,HasCollinearOverlap,UsageClass);
end

function points = appendUniquePoints(points,newPoints,tolerance_m)
    for i = 1:size(newPoints,1)
        if isempty(points) || all(hypot( ...
                points(:,1) - newPoints(i,1), ...
                points(:,2) - newPoints(i,2)) > tolerance_m)
            points(end+1,:) = newPoints(i,:); %#ok<AGROW>
        end
    end
end

function [points,overlap,nonCollinearPoints] = segmentIntersectionPoints( ...
    p1,p2,q1,q2,tolerance_m)

    points = zeros(0,2);
    overlap = false;
    nonCollinearPoints = zeros(0,2);
    r = p2 - p1;
    s = q2 - q1;
    qMinusP = q1 - p1;
    crossRS = cross2d(r,s);
    rLength = norm(r);
    sLength = norm(s);

    parallelTolerance = 1e-12 * max(rLength*sLength,1);

    if rLength <= eps || sLength <= eps
        [distance,closestP,closestQ] = closestPointsOnSegments2D(p1,p2,q1,q2);
        if distance <= tolerance_m
            points = (closestP + closestQ) / 2;
        end
        return;
    end

    if abs(crossRS) > parallelTolerance
        t = cross2d(qMinusP,s) / crossRS;
        u = cross2d(qMinusP,r) / crossRS;
        paramTolerance = tolerance_m / max([rLength,sLength,1]);
        if t >= -paramTolerance && t <= 1 + paramTolerance && ...
                u >= -paramTolerance && u <= 1 + paramTolerance
            t = max(0,min(1,t));
            points = p1 + t*r;
            nonCollinearPoints = points;
            return;
        end

        [distance,closestP,closestQ] = closestPointsOnSegments2D(p1,p2,q1,q2);
        if distance <= tolerance_m
            points = (closestP + closestQ) / 2;
            nonCollinearPoints = points;
        end
        return;
    end

    if abs(cross2d(qMinusP,r)) / rLength > tolerance_m || ...
            abs(cross2d(q2 - p1,r)) / rLength > tolerance_m
        return;
    end

    r2 = dot(r,r);
    tq1 = dot(q1 - p1,r) / r2;
    tq2 = dot(q2 - p1,r) / r2;
    lo = max(0,min(tq1,tq2));
    hi = min(1,max(tq1,tq2));
    paramTolerance = tolerance_m / max(rLength,1);

    if hi < lo - paramTolerance
        [distance,closestP,closestQ] = closestPointsOnSegments2D(p1,p2,q1,q2);
        if distance <= tolerance_m
            points = (closestP + closestQ) / 2;
        end
        return;
    end

    lo = max(0,min(1,lo));
    hi = max(0,min(1,hi));
    if hi - lo > paramTolerance
        overlap = true;
    elseif hi - lo >= -paramTolerance
        points = p1 + ((lo + hi)/2)*r;
        return;
    end
    points = [p1 + lo*r; p1 + hi*r];
    points = appendUniquePoints(zeros(0,2),points,tolerance_m);
end

function [distance,closestP,closestQ] = closestPointsOnSegments2D(p1,p2,q1,q2)
    candidateDistance = zeros(4,1);
    candidateP = zeros(4,2);
    candidateQ = zeros(4,2);

    [candidateDistance(1),~,candidateQ(1,:)] = pointSegmentProjection2D(p1,q1,q2);
    candidateP(1,:) = p1;

    [candidateDistance(2),~,candidateQ(2,:)] = pointSegmentProjection2D(p2,q1,q2);
    candidateP(2,:) = p2;

    [candidateDistance(3),~,candidateP(3,:)] = pointSegmentProjection2D(q1,p1,p2);
    candidateQ(3,:) = q1;

    [candidateDistance(4),~,candidateP(4,:)] = pointSegmentProjection2D(q2,p1,p2);
    candidateQ(4,:) = q2;

    [distance,index] = min(candidateDistance);
    closestP = candidateP(index,:);
    closestQ = candidateQ(index,:);
end

function [distance,t,projection] = pointSegmentProjection2D(point,a,b)
    v = b - a;
    vv = dot(v,v);
    if vv <= eps
        t = 0;
        projection = a;
    else
        t = dot(point - a,v) / vv;
        t = max(0,min(1,t));
        projection = a + t*v;
    end
    distance = norm(point - projection);
end

function classAD = assignObservationalSupportClass(fractionOnTrace,status)
%ASSIGNOBSERVATIONALSUPPORTCLASS Assign automated A-D support class based
% solely on the observed TRACE fraction of the exported BSR (Eq. 5).
    if status == "NO_PATH" || ~isfinite(fractionOnTrace) || ...
            fractionOnTrace < 0 || fractionOnTrace > 1 + 1e-8
        classAD = "NOT_EVALUATED";
    elseif fractionOnTrace >= 0.90
        classAD = "A";
    elseif fractionOnTrace >= 0.75
        classAD = "B";
    elseif fractionOnTrace >= 0.60
        classAD = "C";
    else
        classAD = "D";
    end
end

function audit = auditGapTraceIntersections(allEdges,selectedStates,tolerance_m)
%AUDITGAPTRACEINTERSECTIONS Non-destructive audit of selected explicit GAP
% edges against all mapped observed Rank-1 TRACE edges.
    audit = struct( ...
        'NGapsChecked',0, ...
        'NGapsIntersectingMappedTrace',0, ...
        'NGapIntersections',0, ...
        'NGapNonEndpointIntersections',0, ...
        'AnyGapCrossesMappedTrace',0);

    if isempty(selectedStates) || isempty(allEdges)
        return;
    end

    selectedEdgeIDs = selectedStates(:,1);
    gapEdgeIDs = selectedEdgeIDs(allEdges.EdgeType(selectedEdgeIDs) == "GAP");
    audit.NGapsChecked = numel(gapEdgeIDs);
    if isempty(gapEdgeIDs)
        return;
    end

    observedTraceRows = find(allEdges.EdgeType == "TRACE" & ...
        allEdges.IsObservedTrace);
    if isempty(observedTraceRows)
        return;
    end
    traceIndex = buildTraceSegmentIndex(allEdges,observedTraceRows);

    endpointTol = max(tolerance_m,1.0);
    for ig = 1:numel(gapEdgeIDs)
        e = gapEdgeIDs(ig);
        gx = allEdges.XGeom{e};
        gy = allEdges.YGeom{e};
        if numel(gx) < 2
            continue;
        end
        [pts,hasOverlap] = indexedPolylineIntersectionPoints( ...
            gx,gy,traceIndex,tolerance_m);
        nPts = size(pts,1);
        audit.NGapIntersections = audit.NGapIntersections + nPts;

        if nPts > 0
            dStart = hypot(pts(:,1) - gx(1),pts(:,2) - gy(1));
            dEnd   = hypot(pts(:,1) - gx(end),pts(:,2) - gy(end));
            nonEndpoint = (dStart > endpointTol) & (dEnd > endpointTol);
            nNonEnd = nnz(nonEndpoint);
        else
            nNonEnd = 0;
        end

        if hasOverlap && nNonEnd == 0
            nNonEnd = 1;
        end

        if nNonEnd > 0
            audit.NGapsIntersectingMappedTrace = ...
                audit.NGapsIntersectingMappedTrace + 1;
            audit.NGapNonEndpointIntersections = ...
                audit.NGapNonEndpointIntersections + nNonEnd;
        end
    end

    audit.AnyGapCrossesMappedTrace = ...
        double(audit.NGapNonEndpointIntersections > 0);
end

function diag = assessCandidateUniquenessInMemory( ...
    candidates,allEdges,selectedID,minExtentForCompletion)
%ASSESSCANDIDATEUNIQUENESSINMEMORY Two-stage competitive-pool uniqueness
% assessment matching assign_BSR_classes_from_final_lengths.m (v1.0.3).
    diag = struct( ...
        'CandidateUniqueness',"NOT_EVALUATED", ...
        'CandidateUniquenessBasis',"NOT_EVALUATED", ...
        'NPrimaryEquivalentCandidates',0, ...
        'NCompetitiveCandidates',0, ...
        'NDistinctCompetitivePaths',0, ...
        'SelectedCandidateRank',NaN, ...
        'CompetitiveCandidateRanks',"", ...
        'MaxHausdorffToSelected_m',NaN, ...
        'MinOverlapWithSelected',NaN, ...
        'MaxAbsoluteLengthDifference_m',NaN, ...
        'MaxAbsoluteLengthBias_percent',NaN, ...
        'NGeometriesCompared',0);

    if isempty(candidates)
        return;
    end

    ID = [candidates.CandidateID]';
    R  = [candidates.CandidateRank]';
    E  = [candidates.GlobalExtentCoverage]';
    C  = [candidates.Coverage]';
    NG = [candidates.NumberArtificialGaps]';
    MG = [candidates.MaximumGap_m]';
    TG = [candidates.TotalGap_m]';

    finiteRows = isfinite(ID) & isfinite(R) & isfinite(E) & isfinite(C) & ...
        isfinite(NG) & isfinite(MG) & isfinite(TG);
    if ~any(finiteRows)
        return;
    end

    candValid = candidates(finiteRows);
    ID = ID(finiteRows); R = R(finiteRows); E = E(finiteRows); C = C(finiteRows);
    NG = NG(finiteRows); MG = MG(finiteRows); TG = TG(finiteRows);

    selectedRow = find(ID == selectedID,1,'first');
    if isempty(selectedRow)
        [~,selectedRow] = min(R);
        selectedID = ID(selectedRow);
    end
    diag.SelectedCandidateRank = R(selectedRow);

    complete = E >= minExtentForCompletion;
    if any(complete)
        active = complete;
    else
        active = E >= max(E) - 0.005;
    end
    if ~any(active)
        return;
    end

    active = active & E >= max(E(active)) - 0.005;
    active = active & C >= max(C(active)) - 0.005;
    diag.NPrimaryEquivalentCandidates = nnz(active);
    if diag.NPrimaryEquivalentCandidates == 0
        return;
    end

    NGmin = min(NG(active));
    MGmin = min(MG(active));
    TGmin = min(TG(active));
    competitive = active & NG <= NGmin + 1 & ...
        MG <= MGmin + max(1000,0.05 * max(MGmin,1)) & ...
        TG <= TGmin + max(1000,0.05 * max(TGmin,1));
    competitive = competitive | (ID == selectedID);
    diag.NCompetitiveCandidates = nnz(competitive);
    if diag.NCompetitiveCandidates == 0
        return;
    end

    compIdx = find(competitive);
    diag.CompetitiveCandidateRanks = strjoin(string(sort(R(compIdx))),',');

    signatures = strings(numel(compIdx),1);
    selectedX = [];
    selectedY = [];
    selectedLength = NaN;
    for k = 1:numel(compIdx)
        ci = candValid(compIdx(k));
        st = ci.DirectedEdgeStates;
        if isempty(st)
            signatures(k) = "EMPTY_PATH_" + string(ci.CandidateID);
        else
            signatures(k) = strjoin(string(st(:,1)) + "_" + ...
                string(st(:,2)),"-");
        end
        if ci.CandidateID == selectedID
            [selectedX,selectedY] = assembleCandidatePolylineForAudit( ...
                allEdges,st);
            selectedLength = computePolylineLengthForAudit( ...
                selectedX,selectedY);
        end
    end

    diag.NDistinctCompetitivePaths = numel(unique(signatures));
    diag.CandidateUniquenessBasis = "METRICS_AND_DIRECTED_PATHS";
    if diag.NDistinctCompetitivePaths == 1
        diag.CandidateUniqueness = "UNIQUE_WITHIN_COMPETITIVE_POOL";
    elseif diag.NDistinctCompetitivePaths > 1
        diag.CandidateUniqueness = "AMBIGUOUS";
    end

    if ~isempty(selectedX) && numel(selectedX) >= 2 && ...
            isfinite(selectedLength) && selectedLength > 0
        altHausdorff = zeros(0,1);
        altOverlap = zeros(0,1);
        altLenDiff = zeros(0,1);
        altLenBias = zeros(0,1);
        for k = 1:numel(compIdx)
            ci = candValid(compIdx(k));
            if ci.CandidateID == selectedID
                continue;
            end
            [xAlt,yAlt] = assembleCandidatePolylineForAudit( ...
                allEdges,ci.DirectedEdgeStates);
            if numel(xAlt) < 2
                continue;
            end
            [h,ov] = computeCandidatePolylineDifference( ...
                selectedX,selectedY,xAlt,yAlt);
            Lalt = computePolylineLengthForAudit(xAlt,yAlt);
            altHausdorff(end+1,1) = h; %#ok<AGROW>
            altOverlap(end+1,1) = ov; %#ok<AGROW>
            altLenDiff(end+1,1) = abs(Lalt - selectedLength); %#ok<AGROW>
            altLenBias(end+1,1) = 100 * abs(Lalt - selectedLength) / selectedLength; %#ok<AGROW>
        end
        diag.NGeometriesCompared = numel(altHausdorff);
        if diag.NGeometriesCompared > 0
            diag.MaxHausdorffToSelected_m = max(altHausdorff);
            diag.MinOverlapWithSelected = min(altOverlap);
            diag.MaxAbsoluteLengthDifference_m = max(altLenDiff);
            diag.MaxAbsoluteLengthBias_percent = max(altLenBias);
            diag.CandidateUniquenessBasis = "METRICS_PATHS_AND_GEOMETRY";
        end
    end
end

function [X,Y] = assembleCandidatePolylineForAudit(edges,states)
    X = zeros(0,1);
    Y = zeros(0,1);
    for i = 1:size(states,1)
        e = states(i,1);
        direction = states(i,2);
        x = edges.XGeom{e};
        y = edges.YGeom{e};
        if direction ~= 1
            x = flipud(x);
            y = flipud(y);
        end
        if isempty(X)
            use = 1:numel(x);
        else
            if hypot(X(end) - x(1),Y(end) - y(1)) < 1e-6
                use = 2:numel(x);
            else
                use = 1:numel(x);
            end
        end
        X = [X;x(use)]; %#ok<AGROW>
        Y = [Y;y(use)]; %#ok<AGROW>
    end
end

function L = computePolylineLengthForAudit(X,Y)
    if numel(X) < 2
        L = 0;
    else
        L = sum(hypot(diff(X),diff(Y)),'omitnan');
    end
end

function [hausdorff,overlap] = computeCandidatePolylineDifference(X1,Y1,X2,Y2)
    samplingStep_m = 50;
    overlapTolerance_m = 100;
    [x1,y1] = resamplePolylineForAudit(X1,Y1,samplingStep_m);
    [x2,y2] = resamplePolylineForAudit(X2,Y2,samplingStep_m);
    d12 = pointToPolylineDistanceForAudit(x1,y1,x2,y2);
    d21 = pointToPolylineDistanceForAudit(x2,y2,x1,y1);
    hausdorff = max([d12(:);d21(:)]);
    overlap = 0.5 * (mean(d12 <= overlapTolerance_m) + ...
        mean(d21 <= overlapTolerance_m));
end

function [Xq,Yq] = resamplePolylineForAudit(X,Y,step_m)
    X = X(:); Y = Y(:);
    if numel(X) < 2
        Xq = X; Yq = Y; return;
    end
    cumulative = [0;cumsum(hypot(diff(X),diff(Y)))];
    [cumulative,ia] = unique(cumulative,'stable');
    X = X(ia); Y = Y(ia);
    if numel(cumulative) < 2 || cumulative(end) <= 0
        Xq = X; Yq = Y; return;
    end
    query = (0:step_m:cumulative(end))';
    if query(end) < cumulative(end)
        query(end+1,1) = cumulative(end);
    end
    Xq = interp1(cumulative,X,query,'linear');
    Yq = interp1(cumulative,Y,query,'linear');
end

function d = pointToPolylineDistanceForAudit(PX,PY,X,Y)
    PX = PX(:); PY = PY(:);
    d2 = inf(size(PX));
    for i = 1:numel(X) - 1
        x1 = X(i); y1 = Y(i); vx = X(i+1) - x1; vy = Y(i+1) - y1;
        denom = vx*vx + vy*vy;
        if denom <= 0, continue; end
        t = ((PX - x1)*vx + (PY - y1)*vy) / denom;
        t = max(0,min(1,t));
        dx = PX - (x1 + t*vx); dy = PY - (y1 + t*vy);
        d2 = min(d2,dx.*dx + dy.*dy);
    end
    d = sqrt(d2);
end

function s = buildFailureModesFlags(status,fObs,extent,coverage,maxGap, ...
        backtracking,fallbackUsed,fallbackEdgesUsed,lengthBalancePass, ...
        geometryFlag,candidateUniqueness,anyGapCrossesMappedTrace)
    flags = strings(0,1);
    if status == "NO_PATH"
        flags(end+1) = "NO_PATH";
    elseif status == "PARTIAL" || (isfinite(extent) && extent < 0.98)
        flags(end+1) = "PARTIAL_GLOBAL_EXTENT";
    end
    if status ~= "NO_PATH"
        if ~isfinite(fObs)
            flags(end+1) = "NO_TRACE_SUPPORT_METRIC";
        elseif fObs < 0.60
            flags(end+1) = "LOW_TRACE_SUPPORT";
        end
    end
    if isfinite(coverage) && coverage < 0.50
        flags(end+1) = "LOW_NETWORK_COVERAGE";
    end
    if isfinite(maxGap)
        if maxGap > 10000
            flags(end+1) = "VERY_LARGE_ARTIFICIAL_GAP";
        elseif maxGap > 5000
            flags(end+1) = "LARGE_ARTIFICIAL_GAP";
        end
    end
    if isfinite(backtracking) && backtracking > 0.05
        flags(end+1) = "HIGH_BACKTRACKING";
    end
    if isfinite(fallbackUsed) && fallbackUsed ~= 0
        flags(end+1) = "CONNECTIVITY_FALLBACK_USED";
    end
    if isfinite(fallbackEdgesUsed) && fallbackEdgesUsed > 0
        flags(end+1) = "FALLBACK_EDGE_USED_IN_BSR";
    end
    if isfinite(lengthBalancePass) && lengthBalancePass == 0
        flags(end+1) = "LENGTH_BALANCE_FAIL";
    end
    if geometryFlag == "LOW_TRACE_COVERAGE"
        flags(end+1) = "LOW_TRACE_COVERAGE_FLAG";
    end
    if isfinite(anyGapCrossesMappedTrace) && anyGapCrossesMappedTrace ~= 0
        flags(end+1) = "GAP_CROSSES_MAPPED_TRACE";
    end
    if status ~= "NO_PATH"
        if candidateUniqueness == "AMBIGUOUS"
            flags(end+1) = "CANDIDATE_AMBIGUITY";
        elseif candidateUniqueness == "NOT_EVALUATED"
            flags(end+1) = "CANDIDATE_ANALYSIS_NOT_EVALUATED";
        end
    end
    if isempty(flags)
        s = "NONE_RECORDED";
    else
        s = strjoin(flags,";");
    end
end


function [summaryRows,qualityRows] = appendInvalidInputRows( ...
    summaryRows,qualityRows,eventID,eventInfo,reasonFlag)
%APPENDINVALIDINPUTROWS Log events with missing or degenerate input geometry
% into BSR_summary.csv and BSR_quality_classes.csv with INVALID_INPUT status.
    infoRow = eventInfo(string(eventInfo.IdE) == string(eventID),:);
    mwVal = NaN;
    kinVal = "";
    nameVal = "";
    if ~isempty(infoRow)
        mwVal = infoRow.Mw(1);
        kinVal = infoRow.Kinematics(1);
        nameVal = infoRow.Name(1);
    end

    flags = "INVALID_INPUT;" + string(reasonFlag);

    summaryRows(end+1,:) = { ...
        eventID,nameVal,mwVal,kinVal, ...
        0,0,0,0,0, ...
        0,NaN,false,false,"INVALID_INPUT",0,0,0, ...
        NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN, ...
        NaN,NaN,NaN,NaN,NaN,NaN,NaN,false,NaN, ...
        "NOT_EVALUATED","NOT_EVALUATED","INVALID_INPUT", ...
        "NOT_EVALUATED",flags,"INVALID_INPUT", ...
        NaN,NaN,NaN, ...
        false,0,false,0,0,0,0, ...
        NaN,NaN,NaN,NaN,NaN,NaN, ...
        NaN,NaN,NaN,NaN,NaN,NaN,NaN, ...
        NaN,NaN,NaN,NaN, ...
        0,0,0,0,0, ...
        "INVALID_INPUT",0,0,0,NaN,"",NaN,NaN,NaN,NaN,0}; %#ok<AGROW>

    qualityRows(end+1,:) = { ...
        eventID,string(eventID),nameVal, ...
        "NOT_EVALUATED","INVALID_INPUT","NOT_EVALUATED", ...
        flags,NaN,NaN, ...
        NaN,NaN,NaN,NaN,NaN,NaN,NaN,NaN, ...
        NaN,NaN,NaN,NaN,NaN,NaN, ...
        0,0,NaN,"INVALID_INPUT", ...
        "INVALID_INPUT",0,0,0,NaN,NaN,"", ...
        NaN,NaN,NaN,NaN,0, ...
        0,0,0,0,0,"FRACTION_ON_TRACE_ONLY"}; %#ok<AGROW>
end
