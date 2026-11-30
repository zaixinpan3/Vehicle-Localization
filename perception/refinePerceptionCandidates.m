function fine = refinePerceptionCandidates(frame, candidates, context, cfg)
% refinePerceptionCandidates: Fine point classification for offline mapping.
% Downtown evaluates original points and their neighborhoods only inside
% the immutable coarse candidate pillars. Each evaluated member receives an
% explicit decision; neighboring points supply context without new labels.
    n = numel(frame.x);
    grid = context.voxelGrid;
    ground = context.ground;
    gc = context.groundContext;
    xyz = double([frame.x(:), frame.y(:), frame.z(:)]);
    groundPoint = false(n, 1);
    groundPoint(gc.groundOriginalPointIdx) = true;
    masks = struct("groundPoint", groundPoint, "curb", false(n, 1), ...
        "pole", false(n, 1), ...
        "facade", false(n,1), "trafficSign", false(n,1));
    decisions = struct();
    originalCandidates = candidates;
    if isfield(cfg,'downtownStructure')
        context = prepareDowntownRefinement(context,cfg,candidates,groundPoint);
    end
    if any(ismember(candidates.semanticNames,["pole","facade","trafficSign"])) && ...
            isfield(context,'offGroundVoxelGrid') && ~isfield(context,'downtownStructure')
        [context,candidates]=prepareFineStructuralCandidates(frame,context,candidates,cfg);
    end
    for k = 1:numel(candidates.semanticNames)
        name = candidates.semanticNames(k);
        inCandidate = ismember(grid.pointPillarLinIdx, candidates.pillarIndices{k});
        pointIdx = double(grid.pointIndices(inCandidate));
        if ismember(name,["pole","facade","trafficSign"])
            pointIdx = pointIdx(~groundPoint(pointIdx));
        else
            pointIdx = pointIdx(groundPoint(pointIdx));
        end
        coarsePointIdx = pointIdx;
        points = xyz(pointIdx, :);
        accepted = false(numel(pointIdx), 1);
        switch name
            case "curb"
                if isfield(context,'downtownCurb')
                    detail = context.downtownCurb;
                    pointIdx = double(detail.pointIndices(detail.candidateMask));
                    accepted = detail.acceptedMask(detail.candidateMask);
                    curbDetail = detail;
                else
                radius = cfg.fine.curbCandidateRadiusCells;
                support = conv2(double(ground.curbCellMask),ones(2*radius+1),'same')>0;
                support = support.';
                pointIdx = gc.groundOriginalPointIdx(support(gc.groundCellLinIdx));
                [~,curbDetail] = refineCurbGeometry(xyz,pointIdx,groundPoint,cfg.fine);
                [continued,evaluated,boundaries]=extendCurbBoundaries(xyz,groundPoint,pointIdx,curbDetail.boundaryPointIndices,cfg.fine);
                curbDetail.boundaryPointIndices=[curbDetail.boundaryPointIndices,boundaries];
                % Compare extensions with all observed boundaries, including
                % competitors outside an individual endpoint search window.
                groundXYZ=xyz(groundPoint & all(isfinite(xyz),2),:);
                groundXYCloud=pointCloud([groundXYZ(:,1:2),zeros(size(groundXYZ,1),1)]);
                curbDetail.boundaryPointIndices=validateCurbRoadSupport(xyz,groundXYZ,groundXYCloud, ...
                    curbDetail.boundaryPointIndices,cfg.fine);
                selected=vertcat(curbDetail.boundaryPointIndices{:});
                pointIdx=union(pointIdx,evaluated);accepted=ismember(pointIdx,selected);
                curbDetail.continuationPointIndices=intersect(continued,selected);
                end
                candidateMembers = ismember(grid.pointIndices,pointIdx);
                candidates.pillarIndices{k} = unique(grid.pointPillarLinIdx(candidateMembers));
            case "facade"
                if isfield(context,'facadeSurface')
                    if isfield(context.offGround,'facadePanelPointIndices')
                        pointIdx=double(context.offGround.facadePanelPointIndices);
                        accepted=true(size(pointIdx));
                    else
                        surface = context.facadeSurface;
                        pointIdx = surface.pointIndices(surface.candidateMask);
                        accepted = surface.pointLineIds(surface.candidateMask)>0;
                    end
                    members = ismember(grid.pointIndices,pointIdx);
                    candidates.pillarIndices{k} = unique(grid.pointPillarLinIdx(members));
                else
                    accepted = validateFacadeCandidatePoints(points, context.offGround, cfg.fine);
                end
            case "trafficSign"
                if isfield(context,'downtownStructure')
                    detail = context.downtownStructure.trafficSign;
                    pointIdx = double(detail.pointIndices(detail.candidateMask));
                    accepted = detail.acceptedMask(detail.candidateMask);
                    candidates.pillarIndices{k} = unique(grid.pointPillarLinIdx(ismember(grid.pointIndices,pointIdx)));
                elseif isfield(frame,"intensity")
                    intensity = double(frame.intensity(pointIdx));
                    accepted = isfinite(intensity(:)) & intensity(:) > cfg.offGroundFeatures.trafficSignIntensityThreshold;
                end
            case "pole"
                if isfield(context,'downtownStructure')
                    detail = context.downtownStructure.pole;
                    pointIdx = double(detail.pointIndices(detail.candidateMask));
                    accepted = detail.acceptedMask(detail.candidateMask);
                    if isfield(context.offGround,'shaftPointIndices')
                        pointIdx=union(pointIdx(accepted),double(context.offGround.shaftPointIndices));
                        accepted=true(size(pointIdx));
                    end
                    candidates.pillarIndices{k} = unique(grid.pointPillarLinIdx(ismember(grid.pointIndices,pointIdx)));
                else
                base=true(numel(pointIdx),1);
                if isfield(candidates,'basePolePillarIndices')
                    members=ismember(grid.pointPillarLinIdx,candidates.basePolePillarIndices);
                    base=ismember(pointIdx,double(grid.pointIndices(members)));
                end
                independent=ismember(pointIdx,double(grid.pointIndices(ismember(grid.pointPillarLinIdx,candidates.independentPolePillarIndices))));
                base=base & ~independent;
                accepted(independent)=validatePolePoints(points(independent,:),cfg.fine,context.offGround,context.offGroundVoxelGrid.gridConfig,context.offGroundVoxelGrid.points,true);
                accepted(base)=validatePolePoints(points(base,:),cfg.fine,context.offGround,context.offGroundVoxelGrid.gridConfig,context.offGroundVoxelGrid.points);
                accepted(~base & ~independent)=validatePolePoints(points(~base & ~independent,:),cfg.fine,context.offGround,context.offGroundVoxelGrid.gridConfig,context.offGroundVoxelGrid.points);
                if isfield(cfg.fine,'poleStructureRejectionEnabled') && ...
                        cfg.fine.poleStructureRejectionEnabled && any(accepted)
                    frameXYZ=double([frame.x(:),frame.y(:),frame.z(:)]);
                    frameXYZ=frameXYZ(all(isfinite(frameXYZ),2),:);
                    accepted(accepted)=rejectOverheadAndAdjacentStructure(points(accepted,:),frameXYZ,cfg.fine);
                end
                end
        end
        if isfield(cfg,'downtownStructure')
            selected = pointIdx(accepted);
            assert(all(ismember(selected,coarsePointIdx)), ...
                'perception:FineOutsideCandidate','Fine labels must belong to coarse candidate pillars.');
            % Every candidate member receives a decision, including returns
            % rejected by the initial radiometric or geometric eligibility gate.
            pointIdx = coarsePointIdx;
            accepted = ismember(pointIdx,selected);
        end
        masks.(name)(pointIdx(accepted)) = true;
        decisions.(name) = struct("candidatePointIndices", pointIdx, ...
            "evaluatedPointIndices", pointIdx, "accepted", accepted, ...
            "numEvaluated", numel(pointIdx), "numAccepted", nnz(accepted));
        if name=="curb", decisions.curb.geometry=curbDetail; end
        if name=="facade" && isfield(context,'facadeSurface')
            decisions.facade.planeValidation = context.facadeSurface.planeValidation;
            if isfield(context.offGround,'facadePanelPointIndices')
                decisions.facade.panelPointIndices=context.offGround.facadePanelPointIndices;
            end
        end
        if ismember(name,["pole","trafficSign"]) && isfield(context,'downtownStructure')
            decisions.(name).support = context.downtownStructure.(name);
        end
        if isfield(cfg,'downtownStructure')
            source = originalCandidates.pillarIndices{k};
            members = grid.pointIndices(ismember(grid.pointPillarLinIdx,source));
            assert(all(ismember(pointIdx(accepted),members)), ...
                'perception:FineOutsideCandidate','Fine labels must belong to coarse candidate pillars.');
            candidates.pillarIndices{k} = source;
        end
    end
    fine = struct("featureMasks", masks, "refinement", decisions, "candidates", candidates);
end

function context=prepareDowntownRefinement(context,cfg,candidates,groundPoint)
% Immutable coarse envelopes qualify fine objects; full neighborhoods are context.
    grid=context.voxelGrid;off=context.offGroundVoxelGrid;names=candidates.semanticNames;
    if any(names=="curb")
        g=context.ground;
        envelope=candidateEnvelope(candidates,"curb",g.cellOrigin,g.cellSize,size(g.curbCellMask));
        support=envelope;
        if isfield(g,'precisionContext') && isfield(g.precisionContext,'curb')
            radius=cfg.downtownCurb.boundaryRoadReferenceRadiusCells;
            support=imdilate(envelope,ones(2*radius+1)) & g.precisionContext.curb;
        end
        [~,context.downtownCurb]=detectDowntownCurbs(context.groundContext,context.ground, ...
            grid.points,cfg.downtownCurb,envelope,support);
    end
    surface=struct();zReference=0;
    if ~isempty(grid.points),zReference=min(grid.points(:,3));end
    if any(ismember(names,["facade","pole"]))
        surfaceCfg=cfg.facadeSurface;
        surfaceCfg.trafficSignIntensityThreshold=cfg.offGroundFeatures.trafficSignIntensityThreshold;
        envelope=context.offGround.facadeCellMask;
        if any(names=="facade")
            g=off.pillarGeometry;
            envelope=candidateEnvelope(candidates,"facade",g.origin,g.cellSize,g.mapSize);
        end
        if isfield(context.offGround,'facadeSeedCells')
            envelope=context.offGround.facadeSeedCells;
        end
        support=envelope;
        if isfield(context.offGround,'precisionContext') && isfield(context.offGround.precisionContext,'facade')
            % Completion windows need intact neighboring anchors. The metric
            % bound follows the existing extension and fit-window settings.
            radius=ceil((surfaceCfg.completion.maxExtensionMeters+ ...
                surfaceCfg.completion.localFitWindowMeters)/off.pillarGeometry.cellSize(1));
            support=imdilate(envelope,ones(2*radius+1)) & context.offGround.precisionContext.facade;
        end
        surface=detectFacadeSurfaces(off,zReference,surfaceCfg,envelope,support);
        context.facadeSurface=surface;
    end
    context.downtownStructure=struct();
    if any(ismember(names,["pole","trafficSign"]))
        structureCfg=cfg.downtownStructure;
        structureCfg.intensityThreshold=cfg.offGroundFeatures.trafficSignIntensityThreshold;
        g=off.pillarGeometry;
        masks=struct('pole',candidateEnvelope(candidates,"pole",g.origin,g.cellSize,g.mapSize), ...
            'trafficSign',candidateEnvelope(candidates,"trafficSign",g.origin,g.cellSize,g.mapSize));
        if isfield(context.offGround,'precisionContext') && isfield(context.offGround.precisionContext,'pole')
            radius=ceil(structureCfg.context.lateralAttachment.contextRadiusMeters/g.cellSize(1));
            masks.poleContext=imdilate(masks.pole,ones(2*radius+1)) & context.offGround.precisionContext.pole;
        end
        if isfield(context.offGround,'precisionContext') && isfield(context.offGround.precisionContext,'trafficSign')
            radius=ceil(structureCfg.signSupport.groundSearchRadiusMeters/g.cellSize(1));
            masks.trafficSignContext=imdilate(masks.trafficSign,ones(2*radius+1)) & ...
                context.offGround.precisionContext.trafficSign;
        end
        context.downtownStructure=detectDowntownStructures(off,grid,groundPoint(grid.pointIndices), ...
            zReference,surface,structureCfg,names,masks);
    end
end

function mask=candidateEnvelope(candidates,name,origin,spacing,dims)
% Map immutable public pillar IDs onto a branch's cropped native raster.
    mask=false(dims);index=find(candidates.semanticNames==name,1);
    if isempty(index),return;end
    geometry=candidates.geometry;
    [row,col]=ind2sub(geometry.mapSize,double(candidates.pillarIndices{index}));
    centers=geometry.origin+([col,row]-.5).*geometry.cellSize;
    bins=floor((centers-origin)./spacing)+1;
    valid=all(bins>=1,2) & bins(:,1)<=dims(2) & bins(:,2)<=dims(1);
    mask(sub2ind(dims,bins(valid,2),bins(valid,1)))=true;
end

function keep = rejectOverheadAndAdjacentStructure(points, frameXYZ, cfg)
% rejectOverheadAndAdjacentStructure: Remove accepted pole clusters that are
% tree trunks or building edges. Accepted returns are grouped within
% poleClusterLinkMeters in XY. A cluster is a trunk when returns above its
% top (within poleCanopyRadius, from 0.5 m below the top to
% poleCanopyHeight above it) number more than poleCanopyMinimumPoints,
% occupy more than poleCanopyMaximumSectors of eight azimuth sectors and span
% more than poleCanopyMinimumThickness vertically: a canopy surrounds the
% shaft, whereas a lamp head or a signal arm stays in one or two directions.
% A cluster is attached to a wall when more than poleMaximumAdjacentReturns
% returns lie 0.4-1.0 m from its axis between its lowest and highest return.
% Optional poleMaximumRange (metres from the sensor) removes distant clusters,
% where sparse rings make wall corners look like shafts.
    n=size(points,1);keep=true(n,1);label=zeros(n,1);clusters=0;
    for a=1:n
        if label(a),continue;end
        clusters=clusters+1;queue=a;label(a)=clusters;
        while ~isempty(queue)
            k=queue(end);queue(end)=[];
            add=find(label==0 & hypot(points(:,1)-points(k,1),points(:,2)-points(k,2))<cfg.poleClusterLinkMeters);
            label(add)=clusters;queue=[queue;add]; %#ok<AGROW>
        end
    end
    for c=1:clusters
        members=label==c;p=points(members,:);centre=median(p(:,1:2),1);top=max(p(:,3));bottom=min(p(:,3));
        d=hypot(frameXYZ(:,1)-centre(1),frameXYZ(:,2)-centre(2));
        above=d<=cfg.poleCanopyRadius & d>0.5 & frameXYZ(:,3)>top-0.5 & frameXYZ(:,3)<top+cfg.poleCanopyHeight;
        canopy=false;
        if nnz(above)>cfg.poleCanopyMinimumPoints
            azimuth=atan2(frameXYZ(above,2)-centre(2),frameXYZ(above,1)-centre(1));
            sector=floor(mod(azimuth,2*pi)/(pi/4))+1;
            sectors=nnz(accumarray(sector,1,[8 1])>=3);
            heights=sort(frameXYZ(above,3));m=numel(heights);
            thickness=heights(max(1,ceil(.9*m)))-heights(max(1,ceil(.1*m)));
            canopy=sectors>cfg.poleCanopyMaximumSectors && thickness>cfg.poleCanopyMinimumThickness;
        end
        adjacent=nnz(d<=1.0 & d>0.4 & frameXYZ(:,3)>bottom & frameXYZ(:,3)<top);
        distant=isfield(cfg,'poleMaximumRange') && norm(centre)>cfg.poleMaximumRange;
        if canopy || distant || adjacent>cfg.poleMaximumAdjacentReturns
            keep(members)=false;
        end
    end
end

function accepted = validatePolePoints(points, cfg, offGround, geometry, neighborhoodPoints, requireOutputRun)
    if nargin<6,requireOutputRun=false;end
% validatePolePoints: Fit a vertical line to each connected candidate group,
% then test every member against metric tilt, height and robust radial limits.
    accepted = false(size(points, 1), 1);
    if isempty(points)
        return;
    end
    bins = floor((points(:, 1:2) - geometry.minCorner(1:2)) ./ geometry.voxelSize(1:2)) + 1;
    mapSize = geometry.dims([2, 1]);
    cellIdx = sub2ind(mapSize, bins(:, 2), bins(:, 1));
    mask = false(mapSize); mask(cellIdx) = true;
    labels = bwlabel(mask, 8);
    group = labels(cellIdx);
    for component = unique(group).'
        rows = find(group == component);
        p = points(rows, :);
        if size(p, 1) < cfg.poleMinimumPoints || (max(p(:, 3)) - min(p(:, 3))) < cfg.poleMinimumHeight
            continue;
        end
        % Fine voxel support first qualifies the shaft's vertical extent.
        columns = unique(cellIdx(rows));
        maps = offGround.columnMaps;
        [r, c] = ind2sub(mapSize, columns);
        voxels = maps.voxelStatistics;
        [vr, vc] = ind2sub(mapSize, double(voxels.columnLinIdx));
        inNeighborhood = vr >= min(r)-1 & vr <= max(r)+1 & vc >= min(c)-1 & vc <= max(c)+1;
        inObject = ismember(voxels.columnLinIdx, columns);
        nz = geometry.dims(3);
        objectCounts = accumarray(double(voxels.zBin(inObject)), double(voxels.count(inObject)), [nz 1], @sum, 0);
        neighborCounts = accumarray(double(voxels.zBin(inNeighborhood)), double(voxels.count(inNeighborhood)), [nz 1], @sum, 0);
        ratio = objectCounts ./ max(neighborCounts, 1);
        qualified = objectCounts >= maps.occupiedLayerMinPoints & ratio > cfg.poleMinimumSliceRatio;
        if nnz(qualified)*geometry.voxelSize(3) < cfg.poleMinimumSupportedHeight || ...
                mean(ratio(qualified)) < cfg.poleMinimumSupportRatio || ...
                sum(objectCounts(qualified))/max(sum(neighborCounts(qualified)),1) < cfg.poleMinimumSupportRatio
            continue;
        end
        zBin = floor((p(:,3)-geometry.minCorner(3))/geometry.voxelSize(3))+1;
        supported = qualified(zBin);
        if nnz(supported) < cfg.poleMinimumPoints
            continue;
        end
        z = p(:, 3) - median(p(supported, 3));
        design = [ones(size(z)), z];
        coefficients = design(supported,:) \ p(supported, 1:2);
        if norm(coefficients(2, :)) > tand(cfg.poleMaximumTiltDegrees)
            continue;
        end
        residual = vecnorm(p(:, 1:2) - design * coefficients, 2, 2);
        % Short vertical support must also be tightly concentrated about the
        % fitted axis. Test the whole supported object before trimming points.
        radialRms = sqrt(mean(residual(supported).^2));
        % A broad, elongated transverse surface can fit an upright line but
        % represents a trunk arc or wall strip, not a compact shaft. Measure
        % all supported returns before robust point trimming.
        transverse=p(supported,1:2)-design(supported,:)*coefficients;
        spread=sort(eig(cov(transverse)));
        supportHeight = nnz(qualified)*geometry.voxelSize(3);
        shortSupport = supportHeight <= cfg.poleShortSupportHeight;
        wideSurfaceStd = cfg.poleWideSurfaceMinimumAxisStd;
        % Short support provides less evidence of a shaft. Reject elongated
        % transverse strips at a smaller width before radial point trimming.
        if shortSupport
            wideSurfaceStd = min(wideSurfaceStd,cfg.poleShortSupportWideSurfaceMinimumAxisStd);
        end
        if spread(2)>wideSurfaceStd^2 && ...
                spread(2)>cfg.poleWideSurfaceMinimumAspectRatio^2*max(spread(1),eps)
            continue;
        end
        if shortSupport
            edges=diff([false;qualified;false]);
            runLength=find(edges==-1)-find(edges==1);
            if max(runLength)*geometry.voxelSize(3)<cfg.poleMinimumSupportedHeight || ...
                    norm(coefficients(2,:))>tand(cfg.poleShortSupportMaximumTiltDegrees)
                continue;
            end
        end
        % Apply the same compactness limit at the short-support boundary.
        if shortSupport && radialRms > cfg.poleShortSupportMaximumRadialRms
            continue;
        end
        % A short supported shaft must be isolated even if it dominates its
        % immediate cells. Longer weak-contrast objects use the same check.
        if mean(ratio(qualified)) < cfg.poleLowContrastSupportRatio || ...
                supportHeight <= cfg.poleShortSupportHeight
            [isolated,separation]=validatePoleIsolation(neighborhoodPoints, ...
                [coefficients(1,:),median(p(supported,3))],coefficients(2,:),qualified,geometry,cfg);
            % A dense, tightly upright shaft may dominate per unit XY area
            % without owning most returns in the much larger neighborhood.
            areaRatio=(cfg.poleIsolationNeighborhoodRadius/cfg.poleIsolationCoreRadius)^2-1;
            contrast=separation.coreCount/max(separation.neighborhoodCount-separation.coreCount,1)*areaRatio;
            denseCore=separation.coreCount>=cfg.poleDenseCoreMinimumPoints && ...
                contrast>=cfg.poleDenseCoreMinimumDensityContrast && ...
                norm(coefficients(2,:))<=tand(cfg.poleSparseRecoveryMaximumTiltDegrees) && ...
                radialRms<=cfg.poleSparseRecoveryMaximumRadialRms;
            if ~isolated && ~denseCore,continue;end
        end
        mid = median(residual(supported));
        sigma = max(1.4826 * median(abs(residual(supported) - mid)), cfg.minimumResidualScale);
        limit = min(cfg.poleMaximumRadius, mid + cfg.robustScale * sigma);
        % Weak separation from neighboring returns requires each accepted
        % point to lie closer to the fitted axis; retain the narrow core.
        if mean(ratio(qualified)) < cfg.poleLowContrastSupportRatio
            limit = min(limit,cfg.poleLowContrastMaximumRadius);
        end
        % Establish continuity from actual axis-consistent returns, including
        % sparse cells that do not independently qualify for output labeling.
        connected=residual<=limit;
        connected(connected)=retainContinuousPoleSupport(p(connected,3),cfg);
        keep=supported & connected;
        % Sparse unqualified returns may bridge a tightly fitted shaft. A
        % broad fit must instead prove continuity in its qualified output.
        if requireOutputRun || radialRms>cfg.poleShortSupportMaximumRadialRms
            keep(keep)=retainContinuousPoleSupport(p(keep,3),cfg);
        end
        % Independent recovery must prove continuity, compactness and isolation
        % from the final labeled returns, not disconnected surrounding points.
        if requireOutputRun
            if ~any(keep) || max(p(keep,3))-min(p(keep,3))<cfg.poleRecoveryMinimumHeight,continue;end
            origin=median(p(keep,3));fit=[ones(nnz(keep),1),p(keep,3)-origin]\p(keep,1:2);
            fitResidual=p(keep,1:2)-[ones(nnz(keep),1),p(keep,3)-origin]*fit;
            finalSupport=false(size(qualified));finalSupport(zBin(keep))=true;
            isolationCfg=cfg;isolationCfg.poleIsolationMinimumCoreFraction=cfg.poleIndependentMinimumCoreFraction;
            if norm(fit(2,:))>tand(cfg.poleRecoveryMaximumTiltDegrees) || ...
                    sqrt(mean(sum(fitResidual.^2,2)))>cfg.poleIndependentMaximumRadialRms || ...
                    ~validatePoleIsolation(neighborhoodPoints,[fit(1,:),origin],fit(2,:),finalSupport,geometry,isolationCfg)
                continue;
            end
        end
        accepted(rows)=keep;
    end
end

function [context,candidates]=prepareFineStructuralCandidates(frame,context,candidates,cfg)
% prepareFineStructuralCandidates: Rebuild detailed geometry exclusively offline.
% Fine detection is independent of coarse candidate recall. Existing detailed
% object support and per-point tests remain available for high-quality mapping.
    % Keep the height-histogram phase used to calibrate the structural gates.
    % Use all retained returns (including ground), not only nonground returns.
    % This is an offline support statistic; coarse pillars never index Z.
    zReference=0;
    if ~isempty(context.voxelGrid.points), zReference=min(context.voxelGrid.points(:,3)); end
    fineGrid=voxelizePillars(context.offGroundVoxelGrid,cfg.fine.poleSupportHeightResolution,zReference);
    fineCfg=fineStructuralConfig();
    common=intersect(fieldnames(fineCfg),fieldnames(cfg.offGroundFeatures));
    for k=1:numel(common), fineCfg.(common{k})=cfg.offGroundFeatures.(common{k}); end
    fineCfg.useNativeKernels=isfield(cfg.offGroundFeatures,'useNativeKernels') && cfg.offGroundFeatures.useNativeKernels;
    fineCfg.poleOccupiedLayerMinPoints=cfg.fine.poleSupportMinimumPoints;
    cloudCfg=coarseSemanticProbabilityCloudConfig(cfg.voxel);
    cloudCfg.semanticNames=candidates.semanticNames;
    offGround=analyzeFineStructuralCandidates(fineGrid,fineCfg,cloudCfg);
    fineCandidates=buildPerceptionCandidates(context.voxelGrid,context.ground,offGround,candidates.semanticNames);
    fineCandidates.independentPolePillarIndices=zeros(0,1,'int32');
    if cfg.fine.poleRecoveryEnabled && any(candidates.semanticNames=="pole")
        % Add only strong whole-pillar 3D evidence missed by detailed seeding.
        maps=context.offGround.columnMaps;
        detailed=offGround.columnMaps;
        vox=detailed.voxelStatistics;
        fineSupport=struct('sparseVoxelColumnLinIdx',vox.columnLinIdx, ...
            'sparseVoxelZBin',vox.zBin,'sparseVoxelCount',vox.count, ...
            'sparseMapSize',detailed.mapSize,'sparseNumZLayers',fineGrid.gridConfig.dims(3), ...
            'occupiedLayerMinPoints',detailed.occupiedLayerMinPoints);
        relaxedParams=offGround.poleParams;
        relaxedParams.coreMinRunLayerThreshold=3;
        relaxed=detectPoleCandidates(detailed,offGround.facade.mask,fineSupport,relaxedParams);
        stats=maps.statistics;
        covar=stats.covarianceXYZ;
        slope=covar(:,4:5)./max(covar(:,6),eps);
        radial=sqrt(max(0,covar(:,1)+covar(:,3)-sum(covar(:,4:5).^2,2)./max(covar(:,6),eps)));
        axisEligible=stats.count>=cfg.fine.poleRecoveryMinimumPoints & ...
            stats.maximumXYZ(:,3)-stats.minimumXYZ(:,3)>=cfg.fine.poleRecoveryMinimumHeight & ...
            vecnorm(slope,2,2)<=tand(cfg.fine.poleRecoveryMaximumTiltDegrees) & ...
            radial<=cfg.fine.poleRecoveryMaximumRadialStd;
        recover=axisEligible & context.offGround.poleCellMask(double(stats.pillarIndices));
        [rows,cols]=ind2sub(maps.mapSize,double(stats.pillarIndices(recover)));
        xy=maps.origin+([cols(:) rows(:)]-0.5).*[maps.dx maps.dy];
        geometry=context.voxelGrid.pillarGeometry;
        fineBins=floor((xy-detailed.origin)./[detailed.dx detailed.dy])+1;
        fineIds=sub2ind(detailed.mapSize,fineBins(:,2),fineBins(:,1));
        % A long, tightly upright whole-pillar axis can bridge sparse detailed
        % support. Ordinary recovery retains its existing seed evidence.
        sparseAxis=stats.maximumXYZ(recover,3)-stats.minimumXYZ(recover,3)>=cfg.fine.poleSparseRecoveryMinimumHeight & ...
            vecnorm(slope(recover,:),2,2)<=tand(cfg.fine.poleSparseRecoveryMaximumTiltDegrees) & ...
            radial(recover)<=cfg.fine.poleSparseRecoveryMaximumRadialRms;
        seedIds=double(stats.pillarIndices(recover));
        seedIds=seedIds(relaxed.candidateMask(fineIds) | sparseAxis);
        completed=completeRecoveredPoleShafts(stats,maps.mapSize,seedIds,cfg.fine);
        % Complete an existing detailed seed only when it is a small edge
        % fragment beside a denser, upright shaft. Keep ordinary seeds intact.
        [sr,sc]=ind2sub(maps.mapSize,double(stats.pillarIndices));
        centers=maps.origin+([sc(:) sr(:)]-0.5).*[maps.dx maps.dy];
        sb=floor((centers-detailed.origin)./[detailed.dx detailed.dy])+1;
        sid=sub2ind(detailed.mapSize,sb(:,2),sb(:,1));
        strong=stats.count>=cfg.fine.poleRecoveryMinimumPoints & ...
            stats.maximumXYZ(:,3)-stats.minimumXYZ(:,3)>=cfg.fine.poleRecoveryMinimumHeight & ...
            vecnorm(slope,2,2)<=tand(cfg.fine.poleRecoveryMaximumTiltDegrees) & ...
            radial<=cfg.fine.poleSparseRecoveryMaximumRadialRms;
        edgeSeeds=find(strong & offGround.poleCellMask(sid));
        splitCompleted=zeros(0,1);
        for seed=edgeSeeds(:).'
            adjacent=strong & abs(sr-sr(seed))<=1 & abs(sc-sc(seed))<=1;
            if ~any(stats.count(adjacent)>=cfg.fine.poleBoundaryMinimumCountRatio*stats.count(seed))
                continue;
            end
            initial=double(stats.pillarIndices(seed));
            joined=completeRecoveredPoleShafts(stats,maps.mapSize,initial,cfg.fine);
            joined=completeRecoveredPoleShafts(stats,maps.mapSize,joined,cfg.fine);
            % Never grow beyond the original seed's immediate XY neighbors.
            local=abs(sr-sr(seed))<=1 & abs(sc-sc(seed))<=1;
            joined=intersect(joined,double(stats.pillarIndices(local)));
            if numel(joined)>1,splitCompleted=union(splitCompleted,joined);end
        end
        completed=union(completed,splitCompleted);
        [rows,cols]=ind2sub(maps.mapSize,completed);
        xy=maps.origin+([cols(:) rows(:)]-0.5).*[maps.dx maps.dy];
        bins=floor((xy-geometry.origin)./geometry.cellSize)+1;
        fineBins=floor((xy-detailed.origin)./[detailed.dx detailed.dy])+1;
        fineIds=sub2ind(detailed.mapSize,fineBins(:,2),fineBins(:,1));
        recovered=int32(sub2ind(geometry.mapSize,bins(:,2),bins(:,1)));
        recovered=recovered(~offGround.facade.mask(fineIds));
        channel=find(candidates.semanticNames=="pole");
        fineCandidates.basePolePillarIndices=fineCandidates.pillarIndices{channel};
        if ~isempty(splitCompleted)
            % Move the seed's entire connected base component with its added
            % neighbors, so validation cannot mistake its own shaft for clutter.
            baseMask=false(geometry.mapSize);
            baseMask(fineCandidates.basePolePillarIndices)=true;
            components=bwlabel(baseMask,8);
            [rr,cc]=ind2sub(maps.mapSize,splitCompleted);
            splitXY=maps.origin+([cc(:) rr(:)]-0.5).*[maps.dx maps.dy];
            splitBins=floor((splitXY-geometry.origin)./geometry.cellSize)+1;
            splitIds=sub2ind(geometry.mapSize,splitBins(:,2),splitBins(:,1));
            touched=unique(components(splitIds));touched=touched(touched>0);
            fineCandidates.basePolePillarIndices=setdiff(fineCandidates.basePolePillarIndices,find(ismember(components,touched)));
        end
        fineCandidates.pillarIndices{channel}=union(fineCandidates.pillarIndices{channel},recovered);
        % Recover only a spatially split shaft supported by several compatible
        % whole-pillar axes. Existing candidates retain their normal validator;
        % newly recovered components require stronger output-level evidence.
        mainBins=floor((centers-geometry.origin)./geometry.cellSize)+1;
        mainIds=sub2ind(geometry.mapSize,mainBins(:,2),mainBins(:,1));
        missing=find(axisEligible & ~ismember(mainIds,fineCandidates.pillarIndices{channel}));
        independent=zeros(0,1);
        independentCfg=cfg.fine;independentCfg.poleRecoveryMaximumNeighborAxisRms=cfg.fine.poleIndependentMaximumNeighborAxisRms;
        for seed=missing(:).'
            joined=completeRecoveredPoleShafts(stats,maps.mapSize,double(stats.pillarIndices(seed)),independentCfg);
            members=ismember(double(stats.pillarIndices),joined);
            if numel(joined)>1 && ~any(ismember(mainIds(members),fineCandidates.pillarIndices{channel}))
                independent=union(independent,mainIds(members & ~offGround.facade.mask(sid)));
            end
        end
        fineCandidates.independentPolePillarIndices=int32(independent);
        fineCandidates.pillarIndices{channel}=union(fineCandidates.pillarIndices{channel},int32(independent));

    end
    candidates=fineCandidates;
    candidates.framePointCount=numel(frame.x);
    context.offGround=offGround;
    context.offGroundVoxelGrid=fineGrid;
end
