function scan = perceiveSemanticReturns(frame, cfg)
% Measured XYZ returns in the leveled vehicle frame, before Gaussian fitting.
% Each row keeps the evidence of its selected pillar. Class IDs index grid.semanticNames.
    assert(string(cfg.executionMode)=="coarseProbabilityCloud", ...
        'perception:InvalidExecutionMode','Use the online perception configuration.');
    assert(all(ismember(string(cfg.featureNames),["curb","pole","facade"])), ...
        'perception:InvalidFeatureNames','Temporal sources support curb, pole and facade returns.');
    support = detectSemanticSupport(frame,cfg);
    grid = support.grid;
    parts = cell(numel(grid.semanticNames),1);
    for k = 1:numel(parts)
        name = grid.semanticNames(k);
        selected = support.(name);
        if name=="curb"
            points = support.groundContext.groundPoints;
            probability = support.ground.curbProbability;
        else
            points = support.offGroundVoxelGrid.points;
            probability = support.offGround.(name+"Probability");
        end
        p = double(probability(selected.cells));
        parts{k} = [double(points(selected.rows,:)),repmat(k,numel(p),1),p(:)];
    end
    data = vertcat(zeros(0,5),parts{:});
    data = data(data(:,5)>0,:);
    scan = struct('xyz',data(:,1:3)*grid.projectionRotation.'+grid.projectionTranslation, ...
        'semanticId',data(:,4),'probability',data(:,5),'grid',grid,'curbBoundary',cfg.curbBoundary);
end
