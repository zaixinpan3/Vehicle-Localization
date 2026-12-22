function perception = perceiveFrame(frame, cfg)
% perceiveFrame: Shared pillar analysis for online localization and mapping.
% Both products share a lattice, semantic classifier, facade panels and pole shafts.
% Offline labels address original point indices. Online moments are in the pose frame.
    support = detectSemanticSupport(frame,cfg);
    cfg = support.config;
    mode = string(cfg.executionMode);
    coarseCfg = support.grid;
    featureNames = coarseCfg.semanticNames;
    voxelGrid = support.voxelGrid;
    ground = support.ground;
    offGround = support.offGround;
    groundContext = support.groundContext;
    offGroundVoxelGrid = support.offGroundVoxelGrid;
    useNative = cfg.voxel.useNativeKernels;
    if isfield(support,"facade")
        panelMembers = support.facade.rows;
        cells = support.facade.cells;
        offGround.columnMaps.facadeMoments=aggregatePlanarCellMoments( ...
            offGroundVoxelGrid.points(panelMembers,:),cells,numel(offGround.facadeCellMask), ...
            coarseCfg.projectionRotation,coarseCfg.projectionTranslation,useNative);
    end
    if isfield(support,"pole") && support.pole.hasShafts
        offGround.columnMaps.poleMoments=aggregatePlanarCellMoments( ...
            offGroundVoxelGrid.points(support.pole.rows,:),support.pole.cells,numel(offGround.poleCellMask), ...
            coarseCfg.projectionRotation,coarseCfg.projectionTranslation,useNative);
    end
    candidates = buildPerceptionCandidates(voxelGrid, ground, offGround, coarseCfg.semanticNames);
    geometryGround=ground;
    useBoundary=isfield(support,"curb");
    if useBoundary
        face=support.curb.rows;
        cells=support.curb.cells;
        boundaryDetails=support.curb.details;
        geometryGround.moments=aggregatePlanarCellMoments(groundContext.groundPoints(face,:), ...
            cells,numel(ground.curbCellMask),coarseCfg.projectionRotation,coarseCfg.projectionTranslation,useNative);
        geometryGround.stats.countMap=reshape(geometryGround.moments.count,ground.cellMapSize);
        geometryGround.curbCellMask=geometryGround.stats.countMap>0;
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
        if useBoundary
            perception.diagnostics.curbBoundaryFit=boundaryDetails;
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
