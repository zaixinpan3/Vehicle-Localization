function fine = refinePerceptionCandidates(frame, candidates, context, cfg)
% Validate original nonground and ground returns within each coarse envelope.
    n = numel(frame.x);
    grid = context.voxelGrid;
    groundPoint = false(n,1);
    groundPoint(context.groundContext.groundOriginalPointIdx) = true;
    masks = struct("groundPoint",groundPoint,"curb",false(n,1), ...
        "pole",false(n,1),"facade",false(n,1),"trafficSign",false(n,1));
    decisions = struct();
    context = prepareRefinement(context,cfg,candidates,groundPoint);
    for k = 1:numel(candidates.semanticNames)
        name = candidates.semanticNames(k);
        members = ismember(grid.pointPillarLinIdx,candidates.pillarIndices{k});
        indices = double(grid.pointIndices(members));
        if name=="curb"
            indices = indices(groundPoint(indices));
            detail = context.downtownCurb;
            selected = double(detail.pointIndices(detail.acceptedMask));
        else
            indices = indices(~groundPoint(indices));
            if name=="facade"
                selected = double(context.offGround.facadePanelPointIndices);
            else
                detail = context.downtownStructure.(name);
                selected = double(detail.pointIndices(detail.acceptedMask));
                if name=="pole"
                    selected = union(selected,double(context.offGround.shaftPointIndices));
                end
            end
        end
        assert(all(ismember(selected,indices)), 'perception:FineOutsideCandidate', ...
            'Fine labels must belong to coarse candidate pillars.');
        accepted = ismember(indices,selected);
        masks.(name)(selected) = true;
        decisions.(name) = struct("candidatePointIndices",indices,"evaluatedPointIndices",indices, ...
            "accepted",accepted,"numEvaluated",numel(indices),"numAccepted",nnz(accepted));
        switch name
            case "curb"
                decisions.curb.geometry = detail;
            case "facade"
                decisions.facade.planeValidation = context.facadeSurface.planeValidation;
                decisions.facade.panelPointIndices = context.offGround.facadePanelPointIndices;
            otherwise
                decisions.(name).support = detail;
        end
    end
    fine = struct("featureMasks",masks,"refinement",decisions,"candidates",candidates);
end

function context=prepareRefinement(context,cfg,candidates,groundPoint)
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
    if any(names=="facade")
        surfaceCfg=cfg.facadeSurface;
        surfaceCfg.trafficSignIntensityThreshold=cfg.offGroundFeatures.trafficSignIntensityThreshold;
        g=off.pillarGeometry;
        envelope=candidateEnvelope(candidates,"facade",g.origin,g.cellSize,g.mapSize);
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
    elseif any(names=="pole")
        % Without a facade channel there are no wall seeds or plane inliers to exclude.
        surface.seedLineMap=false(off.pillarGeometry.mapSize);
        surface.pointLineIds=zeros(numel(off.pointIndices),1);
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
