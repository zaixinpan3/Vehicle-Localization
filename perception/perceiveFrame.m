function perception = perceiveFrame(frame, cfg)
% perceiveFrame: Shared pillar analysis for online localization and mapping.
% coarseProbabilityCloud (default) returns semantic pillar candidates and
% planar Gaussian components. Mississippi and Downtown measure curb components from
% observed face returns. Diagnostics expose their original indices
% alongside the candidate pillars and their unrefined statistics.
% Downtown coarse candidates depend only on whole-pillar distribution
% statistics. Offline mapping uses its own fine point validation
% within those immutable candidates. Online curb moments use measured face support.
% Offline featureMasks address the original input point order. Ground segmentation is common
% preprocessing in both modes, not point-level semantic feature refinement.
% cfg is produced by perceptionConfig; frame requires x, y, z fields.
    assert(isstruct(frame) && all(isfield(frame, ["x", "y", "z"])), ...
        "frame must be a point-cloud struct with x, y, and z fields.");
    assert(isstruct(cfg) && all(isfield(cfg, ["voxel", "groundSegmentation", "groundFeatures", "offGroundFeatures"])), ...
        "cfg must be a struct from perceptionConfig.");

    mode = string(cfg.executionMode);
    featureNames = validatePerceptionFeatureNames(cfg.featureNames);
    backend = "auto";
    if isfield(cfg, "executionBackend"), backend = cfg.executionBackend; end
    useNative = perceptionNativeAvailable(backend);
    cfg.voxel.useNativeKernels = useNative;
    cfg.groundSegmentation.useNativeKernels = useNative;
    cfg.groundFeatures.road.useNativeKernels = useNative;
    cfg.groundFeatures.curb.useNativeKernels = useNative;
    cfg.groundFeatures.curb.compactRaster = (~isfield(cfg,"compactGroundRaster") || cfg.compactGroundRaster);
    cfg.offGroundFeatures.useNativeKernels = useNative;
    assert(any(mode == ["coarseProbabilityCloud", "offline"]), ...
        "perception:InvalidExecutionMode", "Use coarseProbabilityCloud or offline.");
    assert(isfield(cfg.voxel, "executionMode") && string(cfg.voxel.executionMode) == mode, ...
        "perception:LatticeModeMismatch", ...
        "cfg.voxel serves %s; build the configuration with perceptionConfig(dataset, ""%s"").", ...
        string(cfg.voxel.executionMode), mode);
    voxelGrid = pillarizePointCloud(frame, cfg.voxel);
    groundPointIdx = segmentGround(voxelGrid, cfg.groundSegmentation);
    [groundContext, offGroundVoxelGrid] = buildBranchInputs( ...
        frame, voxelGrid, groundPointIdx, cfg.voxel.voxelSize(1:2), cfg.groundFeatures.curb);
    if isfield(cfg.offGroundFeatures, "facadeMaximumBaseHeight")
        offGroundVoxelGrid.groundHeightMap = pillarGroundHeight(voxelGrid, groundPointIdx, ...
            numel(frame.x), offGroundVoxelGrid.pillarGeometry);
    end

    coarseCfg = resolveCoarseProbabilityCloudConfig(cfg);
    ground = struct();
    if any(featureNames=="curb")
        ground = analyzeGroundPillars(groundContext, cfg.groundFeatures, coarseCfg);
    end
    offGround = struct();
    if any(ismember(featureNames,["pole","facade","trafficSign"])) || ...
            (isfield(cfg,'downtownStructure') && any(featureNames=="curb"))
        if isfield(cfg,'downtownStructure')
            offGround = analyzeDowntownPillarStatistics(offGroundVoxelGrid,cfg.offGroundFeatures,coarseCfg,groundContext);
        else
            offGround = analyzeStructuralPillars(offGroundVoxelGrid,cfg.offGroundFeatures,coarseCfg);
        end
    end
    if isfield(cfg,'downtownCandidates')
        [ground,offGround] = classifyDowntownPillarStatistics(ground,offGround,featureNames,cfg.downtownCandidates);
    elseif mode=="coarseProbabilityCloud" && isfield(cfg,"semanticPrecision")
        [ground,offGround]=filterSemanticPillarCandidates(ground,offGround,featureNames,cfg.semanticPrecision,groundContext,offGroundVoxelGrid);
    end
    if isfield(cfg,'facadePanel') && any(featureNames=="facade")
        offGround.facadeSeedCells=offGround.facadeCellMask;
        panelMembers=continueFacadePanels(offGroundVoxelGrid,offGround.facadeSeedCells,cfg.facadePanel);
        panelMembers=refineFacadePanelSupport(offGroundVoxelGrid,offGround.facadeSeedCells, ...
            panelMembers,cfg.facadePanel,cfg.facadeSurface.seed);
        cells=offGroundVoxelGrid.pointPillarLinIdx(panelMembers);
        offGround.facadeCellMask=false(size(offGround.facadeSeedCells));
        offGround.facadeCellMask(cells)=true;
        offGround.columnMaps.facadeMoments=aggregatePlanarCellMoments( ...
            offGroundVoxelGrid.points(panelMembers,:),cells,numel(offGround.facadeCellMask), ...
            coarseCfg.projectionRotation,coarseCfg.projectionTranslation,useNative);
        offGround.facadeProbability(~offGround.facadeCellMask)=0;
        offGround.facade.lineMap(~offGround.facadeCellMask)=0;
        offGround.facadeProbability(cells)=max(.5,offGround.facadeProbability(cells));
        offGround.facadePanelPointIndices=offGroundVoxelGrid.pointIndices(panelMembers);
        offGround.facade.mask=offGround.facadeCellMask;
        offGround.facade.pillarLinIdx=find(offGround.facadeCellMask);
        offGround.facade.pillarLineIdx=double(offGround.facade.lineMap(offGround.facade.pillarLinIdx));
    end
    if isfield(offGround,'shaftSeeds')
        shafts=exposedPoleShafts(offGroundVoxelGrid,offGround.shaftSeeds,cfg.downtownStructure);
        pillarIds=offGroundVoxelGrid.pointPillarLinIdx;
        cells=pillarIds(shafts);
        if any(shafts)
            % Confirmed shafts contribute only their measured inliers to the
            % online Gaussian. Other pole cells retain whole-pillar support.
            whole=offGround.poleCellMask;
            whole(cells)=false;
            members=shafts | whole(pillarIds);
            offGround.columnMaps.poleMoments=aggregatePlanarCellMoments( ...
                offGroundVoxelGrid.points(members,:),pillarIds(members),numel(whole), ...
                coarseCfg.projectionRotation,coarseCfg.projectionTranslation,useNative);
        end
        offGround.poleCellMask(cells)=true;
        offGround.poleProbability(cells)=max(.5,offGround.poleProbability(cells));
        offGround.candidates.candidateMask=offGround.poleCellMask;
        offGround.shaftPointIndices=offGroundVoxelGrid.pointIndices(shafts);
    end
    candidates = buildPerceptionCandidates(voxelGrid, ground, offGround, coarseCfg.semanticNames);
    geometryGround=ground;boundaryDetails=table();
    useBoundary=mode=="coarseProbabilityCloud" && any(featureNames=="curb") && ...
        isfield(cfg,'curbBoundary') && cfg.curbBoundary.enabled;
    useFaceReturns=useBoundary && isfield(cfg.curbBoundary,'useFaceReturns') && cfg.curbBoundary.useFaceReturns;
    if useBoundary
        if useFaceReturns
            fitGround=ground;
            rotation=coarseCfg.projectionRotation;translation=coarseCfg.projectionTranslation;
            if isfield(cfg,'downtownCurb')
                % Downtown pillars and ground returns live in mount-corrected axes.
                ids=find(ground.curbCellMask);
                centers=([ground.moments.mean(ids,:),ground.moments.meanZ(ids)]-translation)*rotation;
                fitGround.moments.mean(ids,:)=centers(:,1:2);
                fitGround.moments.meanZ(ids)=centers(:,3);
                rotation=eye(3);translation=zeros(1,3);
            end
            [~,boundaryDetails,face]=estimateCurbBoundaryGeometry(fitGround,groundContext, ...
                rotation,translation,cfg.curbBoundary);
            [col,row]=ind2sub(fliplr(ground.cellMapSize),groundContext.groundCellLinIdx(face));
            cells=sub2ind(ground.cellMapSize,row,col);
            geometryGround.moments=aggregatePlanarCellMoments(groundContext.groundPoints(face,:), ...
                cells,numel(ground.curbCellMask),coarseCfg.projectionRotation,coarseCfg.projectionTranslation,useNative);
            geometryGround.stats.countMap=reshape(geometryGround.moments.count,ground.cellMapSize);
            geometryGround.curbCellMask=geometryGround.stats.countMap>0;
        else
            [geometryGround.moments,boundaryDetails]=estimateCurbBoundaryGeometry(ground,groundContext, ...
                coarseCfg.projectionRotation,coarseCfg.projectionTranslation,cfg.curbBoundary);
        end
    end
    probabilityCloud = buildCoarseSemanticProbabilityCloud(geometryGround, offGround, coarseCfg);
    if useBoundary
        probabilityCloud=applyCurbBoundaryScatter(probabilityCloud,cfg.curbBoundary);
    end
    perception = struct("executionMode", "coarseProbabilityCloud", ...
        "probabilityCloud", probabilityCloud, "candidates", candidates, ...
        "featureNames",featureNames);
    perception.sourceSummary = struct("numFramePoints", double(numel(frame.x)), ...
        "numRetainedPoints", double(voxelGrid.numFilteredPoints), ...
        "numGroundPoints", double(size(groundContext.groundPoints, 1)), ...
        "numOffGroundPoints", double(size(offGroundVoxelGrid.points, 1)));
    if logical(coarseCfg.storeDiagnostics)
        perception.diagnostics = struct("ground", ground, "offGround", offGround, "pillars", voxelGrid.statistics, ...
            "groundPointContext",groundContext,"offGroundPointContext",offGroundVoxelGrid);
        if useBoundary,perception.diagnostics.curbBoundaryFit=boundaryDetails;end
        if useFaceReturns
            perception.diagnostics.curbPointIndices=groundContext.groundOriginalPointIdx(face);
        end
    end
    if mode == "offline"
        context = struct("voxelGrid", voxelGrid, "groundContext", groundContext, ...
            "offGroundVoxelGrid", offGroundVoxelGrid, "ground", ground, "offGround", offGround);
        fine = refinePerceptionCandidates(frame, candidates, context, cfg);
        perception.executionMode = "offline";
        perception.featureMasks = fine.featureMasks;
        perception.refinement = fine.refinement;
        perception.fineCandidates = fine.candidates;
    end
end

function [groundContext, offGroundVoxelGrid] = buildBranchInputs(frame, voxelGrid, groundPointIdx, cellSizeXY, curbCfg)
% Split retained returns into ground and nonground whole-pillar statistics.
    pointIndices = double(voxelGrid.pointIndices(:));
    numFramePoints = numel(frame.x);
    groundMaskOriginal = buildMaskFromIndices(groundPointIdx, numFramePoints);
    groundPointMask = false(size(pointIndices));
    validPointIdx = isfinite(pointIndices) & pointIndices >= 1 & pointIndices <= numFramePoints & pointIndices == floor(pointIndices);
    groundPointMask(validPointIdx) = groundMaskOriginal(pointIndices(validPointIdx));
    groundXYView = buildGroundXYView(voxelGrid, cellSizeXY, groundPointMask, curbCfg);
    pointCellLinIdx = double(groundXYView.pointCellLinIdx(:));
    validGroundMap = groundPointMask & isfinite(pointCellLinIdx) & pointCellLinIdx >= 1;
    offGroundPointMask = ~groundPointMask;

    groundContext = struct();
    groundContext.groundVoxelGrid = voxelGrid;
    groundContext.groundPointIdx = double(groundPointIdx(:));
    groundContext.groundXYView = groundXYView;
    groundContext.groundPoints = double(voxelGrid.points(validGroundMap, :));
    groundContext.groundOriginalPointIdx = double(pointIndices(validGroundMap));
    groundContext.groundCellLinIdx = double(pointCellLinIdx(validGroundMap));

    offGroundVoxelGrid = subsetOffGroundPillars(voxelGrid, offGroundPointMask);
end

function xyView = buildGroundXYView(voxelGrid, cellSizeXY, groundPointMask, curbCfg)
% buildGroundXYView: Build the XY pillar view required by
% ground analysis directly from whole pillars, including
% per-point XY cell assignments and per-cell point lookup metadata.
%
% Input:
%   voxelGrid: pillarizePointCloud output with retained points
%   cellSizeXY: [1 x 2] XY cell size in meters
%
% Output:
%   xyView: struct with countMap, zRangeMap, geometry, point-to-cell
%       assignments, and occupied cell lookup arrays
    cellSizeXY = double(cellSizeXY(:).');
    if isscalar(cellSizeXY)
        cellSizeXY = [cellSizeXY, cellSizeXY];
    else
        cellSizeXY = cellSizeXY(1:2);
    end
    assert(all(isfinite(cellSizeXY)) && all(cellSizeXY > 0), "cellSizeXY must contain positive finite values.");
    points = double(voxelGrid.points);
    gridCfg = voxelGrid.gridConfig;
    minCorner = double(gridCfg.minCorner(1:2));
    maxCorner = double(gridCfg.maxCorner(1:2));
    dimsXY = max(ceil((maxCorner - minCorner) ./ cellSizeXY), 1);
    xEdges = minCorner(1) + (0:dimsXY(1)) .* cellSizeXY(1);
    yEdges = minCorner(2) + (0:dimsXY(2)) .* cellSizeXY(2);
    xCenters = xEdges(1:end-1) + (0.5 .* cellSizeXY(1));
    yCenters = yEdges(1:end-1) + (0.5 .* cellSizeXY(2));
    % Keep the original lattice phase when trimming empty ground margins.
    % All ground points and a halo survive; off-ground points outside this
    % raster remain in the separate structural branch.
    % Branch views use the already assigned shared lattice, including points
    % on exact boundaries; no second point-to-pillar quantization is needed.
    xBin = double(voxelGrid.pointPillarSub(:,1));
    yBin = double(voxelGrid.pointPillarSub(:,2));
    first = [1 1]; last = dimsXY;
    if isfield(curbCfg,"compactRaster") && curbCfg.compactRaster && any(groundPointMask)
        padding = ceil(max([curbCfg.detrendBoxRadiusCells+1, curbCfg.relativeHeightRadiusCells, ...
            curbCfg.linearityRadiusMeters./cellSizeXY, curbCfg.directionalLineRadiusCells+1, ...
            curbCfg.componentFillSupportRadiusCells, curbCfg.extractionStandaloneBridgeRadiusCells]))+2;
        first = max([min(xBin(groundPointMask)),min(yBin(groundPointMask))]-padding,1);
        last = min([max(xBin(groundPointMask)),max(yBin(groundPointMask))]+padding,dimsXY);
        if prod(last-first+1)>0.85*prod(dimsXY), first=[1 1]; last=dimsXY; end
    end
    xCenters = xCenters(first(1):last(1)); yCenters = yCenters(first(2):last(2));
    xEdges = xEdges(first(1):last(1)+1); yEdges = yEdges(first(2):last(2)+1);
    minCorner = minCorner+(first-1).*cellSizeXY;
    dimsXY = last-first+1;
    xBin = xBin-first(1)+1; yBin = yBin-first(2)+1;
    [xMap, yMap] = meshgrid(single(xCenters), single(yCenters));

    xyView = struct();
    xyView.viewType = "xyPillar";
    xyView.pillarOffset = first-1;
    xyView.origin = double(minCorner(:).');
    xyView.cellSize = double(cellSizeXY(:).');
    xyView.gridSize = double(dimsXY(:).');
    xyView.xEdges = double(xEdges(:).');
    xyView.yEdges = double(yEdges(:).');
    xyView.xCenters = double(xCenters(:).');
    xyView.yCenters = double(yCenters(:).');
    xyView.xMap = xMap;
    xyView.yMap = yMap;
    xyView.countMap = zeros(dimsXY(2), dimsXY(1), "single");
    xyView.zRangeMap = zeros(dimsXY(2), dimsXY(1), "single");
    xyView.occupiedMask = false(dimsXY(2), dimsXY(1));
    xyView.pointLocalIdx = zeros(0, 1, "int32");
    xyView.pointIndices = zeros(0, 1, "int32");
    xyView.pointCellXBin = zeros(0, 1, "int32");
    xyView.pointCellYBin = zeros(0, 1, "int32");
    xyView.pointCellLinIdx = zeros(0, 1, "int32");
    xyView.occupiedCellLinIdx = zeros(0, 1, "int32");
    xyView.cellPointOffsets = int32(1);
    xyView.cellPointLocalIdx = zeros(0, 1, "int32");
    xyView.cellPointIndices = zeros(0, 1, "int32");
    xyView.sourceVoxelGrid = voxelGrid;
    if isempty(points)
        return;
    end
    valid = isfinite(xBin) & isfinite(yBin);
    valid = valid & xBin >= 1 & xBin <= dimsXY(1) & yBin >= 1 & yBin <= dimsXY(2);
    if ~any(valid)
        return;
    end
    pointLocalIdx = int32(find(valid));
    pointIndices = int32(voxelGrid.pointIndices(valid));
    pointCellXBin = int32(xBin(valid));
    pointCellYBin = int32(yBin(valid));
    pointCellLinIdx = int32(sub2ind(dimsXY, double(pointCellXBin), double(pointCellYBin)));
    zVals = points(valid, 3);
    numCells = prod(dimsXY);
    countsVec = accumarray(double(pointCellLinIdx), 1, [numCells, 1], @sum, 0);
    zMinVec = accumarray(double(pointCellLinIdx), zVals, [numCells, 1], @min, NaN);
    zMaxVec = accumarray(double(pointCellLinIdx), zVals, [numCells, 1], @max, NaN);
    zRangeVec = zeros(numCells, 1);
    validSpan = isfinite(zMinVec) & isfinite(zMaxVec);
    zRangeVec(validSpan) = max(0, zMaxVec(validSpan) - zMinVec(validSpan));
    xyView.countMap = reshape(single(countsVec), dimsXY(1), dimsXY(2)).';
    xyView.zRangeMap = reshape(single(zRangeVec), dimsXY(1), dimsXY(2)).';
    xyView.occupiedMask = xyView.countMap > 0;
    xyView.xMap(~xyView.occupiedMask) = NaN;
    xyView.yMap(~xyView.occupiedMask) = NaN;
    xyView.pointLocalIdx = pointLocalIdx;
    xyView.pointIndices = pointIndices;
    xyView.pointCellXBin = pointCellXBin;
    xyView.pointCellYBin = pointCellYBin;
    xyView.pointCellLinIdx = zeros(size(points,1),1,"int32");
    xyView.pointCellLinIdx(valid) = pointCellLinIdx;
    xyView.occupiedCellLinIdx = int32(find(countsVec>0));
    if ~isfield(curbCfg,"compactRaster") || ~curbCfg.compactRaster
        [sortedCellLinIdx, sortOrder] = sort(double(pointCellLinIdx(:)));
        occupiedStartIdx = find([true; diff(sortedCellLinIdx) ~= 0]);
        xyView.cellPointOffsets = int32([occupiedStartIdx; numel(sortedCellLinIdx) + 1]);
        xyView.cellPointLocalIdx = int32(pointLocalIdx(sortOrder));
        xyView.cellPointIndices = int32(pointIndices(sortOrder));
    end
end

function heights = pillarGroundHeight(voxelGrid, groundPointIdx, numFramePoints, target)
% pillarGroundHeight: Median ground-return height of every pillar of the
% (cropped) target lattice. Pillars without ground returns take the nearest
% ground-bearing pillar within three pillars and remain NaN beyond.
    isGround = false(numFramePoints, 1);
    isGround(double(groundPointIdx)) = true;
    rows = isGround(double(voxelGrid.pointIndices));
    dims = double(voxelGrid.pillarGeometry.mapSize);
    full = nan(dims);
    if any(rows)
        full(:) = accumarray(double(voxelGrid.pointPillarLinIdx(rows)), double(voxelGrid.points(rows, 3)), ...
            [prod(dims) 1], @median, NaN);
        known = ~isnan(full);
        [distance, nearest] = bwdist(known);
        fill = ~known & distance <= 3;
        full(fill) = full(nearest(fill));
    end
    offset = round((double(target.origin) - double(voxelGrid.pillarGeometry.origin)) ./ double(target.cellSize));
    heights = full(offset(2) + (1:target.mapSize(1)), offset(1) + (1:target.mapSize(2)));
end

function pillars = subsetOffGroundPillars(source, selected)
% subsetOffGroundPillars: Retain branch members on the original XY lattice.
% Crop empty XY margins only; never create a vertical index or a finer cell.
    pillars = source;
    pillars.sourcePillarGeometry=source.pillarGeometry;
    pillars.points=source.points(selected,:);
    pillars.pointIndices=source.pointIndices(selected);
    pillars.pointAttributes=filterPerceptionAttributes(source.pointAttributes,find(selected));
    bins=double(source.pointPillarSub(selected,:));
    spacing=source.pillarGeometry.cellSize;
    first=[1 1]; last=[1 1];
    if ~isempty(bins), first=min(bins,[],1); last=max(bins,[],1); end
    bins=bins-first+1;
    dims=last-first+1;
    lower=source.pillarGeometry.origin+(first-1).*spacing;
    pillars.pillarGeometry=struct('origin',lower,'cellSize',spacing,'mapSize',dims([2 1]),'layout',"NyNx");
    pillars.gridConfig=struct('dims',dims,'voxelSize',spacing,'minCorner',lower, ...
        'maxCorner',lower+dims.*spacing,'origin',lower+spacing/2);
    pillars.pointPillarSub=int32(bins);
    pillars.pointPillarLinIdx=int32(sub2ind(dims([2 1]),bins(:,2),bins(:,1)));
    pillars.numFilteredPoints=size(bins,1);
    pillars=rmfield(pillars,'statistics');
end

function coarseCfg = resolveCoarseProbabilityCloudConfig(cfg)
% resolveCoarseProbabilityCloudConfig: Select the configured coarse product
% settings or their repository defaults.
    if isfield(cfg, "coarseProbabilityCloud") && isstruct(cfg.coarseProbabilityCloud)
        coarseCfg = cfg.coarseProbabilityCloud;
    else
        coarseCfg = coarseSemanticProbabilityCloudConfig(cfg.voxel);
    end
    coarseCfg.semanticNames = validatePerceptionFeatureNames(cfg.featureNames);
    calibration=lidarFrameCalibrationConfig();
    if isfield(cfg,'frameCalibration'), calibration=validateLidarFrameCalibration(cfg.frameCalibration); end
    if ~isfield(coarseCfg,'projectionTranslation'), coarseCfg.projectionTranslation=[0 0 0]; end
    coarseCfg.projectionTranslation=coarseCfg.projectionTranslation+calibration.translation*coarseCfg.projectionRotation.';
    coarseCfg.projectionRotation=coarseCfg.projectionRotation*calibration.rotation;
    coarseCfg.frameCalibration=calibration;
end
