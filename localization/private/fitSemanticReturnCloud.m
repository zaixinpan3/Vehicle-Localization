function [cloud,current] = fitSemanticReturnCloud(points,scan,cfg,valid)
% Group corroborated points only after transport. A dense frame can contribute
% at most one unit of occupancy per class/cell, independent of the window size.
    grid = scan.grid;
    bins = floor((points.xyz(:,1:2)-[grid.xMin,grid.yMin])/grid.resolution);
    [~,~,cellId] = unique([points.semanticId,bins],'rows');
    counts = accumarray(cellId,1);
    use = counts(cellId)>=grid.minimumPointsPerComponent;
    [cloud,ids] = fitCells(points,cellId,use,scan,cfg,valid,false);
    fresh = use & points.frame==points.currentFrame;
    [current,liveIds] = fitCells(points,cellId,fresh,scan,cfg,valid,true);
    n = numel(ids);
    [~,target] = ismember(liveIds,ids);
    evidence = struct('mean',zeros(n,3),'covariance',zeros(3,3,n), ...
        'available',false(n,1),'scope',"currentAcquisitionOnly");
    evidence.available(target) = true;
    evidence.mean(target,:) = current.heightEvidence.mean;
    evidence.covariance(:,:,target) = current.heightEvidence.covariance;
    cloud.heightEvidence = evidence;
end

function [cloud,ids] = fitCells(points,cellId,use,scan,cfg,valid,currentOnly)
    grid = scan.grid;
    xyz = points.xyz(use,:);
    [ids,first,group] = unique(cellId(use));
    n = numel(ids);
    labels = points.semanticId(use);
    names = grid.semanticNames(:);
    frame = points.frame(use);
    [~,row,subgroup] = unique(group+frame*n);
    count = accumarray(subgroup,1);
    occupied = -expm1(-count/grid.occupancySaturationPointCount);
    hits = accumarray(group(row),1,[n 1]);
    occupancy = accumarray(group(row),occupied,[n 1]);
    prior = occupied(subgroup).*points.probability(use)./count(subgroup);
    base = accumarray(group,prior,[n 1]);
    w = prior.*points.support(use);
    mass = accumarray(group,w,[n 1]);
    w = w./mass(group);

    % Reduce around the weighted mean to preserve thin surfaces at long range.
    reduce = @(values) accumarray(group,w.*values,[n 1]);
    mu = [reduce(xyz(:,1)),reduce(xyz(:,2))];
    d = xyz(:,1:2)-mu(group,:);
    S = regularizePlanarScatter(reduce(d(:,1).^2),reduce(d(:,1).*d(:,2)),reduce(d(:,2).^2),grid);
    strength = base./hits;
    c = struct('numComponents',n,'semanticName',names(labels(first)), ...
        'mean',mu,'covariance',S,'mixtureWeight',strength/sum(strength), ...
        'occupancyProbability',occupancy./hits,'semanticProbability',base./occupancy);
    if valid
        % The matcher multiplies mixtureWeight by temporalStability exactly once.
        c.temporalStability = min(1,mass./base.*(hits/cfg.maximumFrames));
        c.detectionFrameCount = hits;
    end
    if currentOnly
        z = reduce(xyz(:,3));
        dz = xyz(:,3)-z(group);
        cross = [reduce(d(:,1).*dz),reduce(d(:,2).*dz)];
        conditional = pagemldivide(S,reshape(cross.',2,1,n));
        explained = sum(cross.*reshape(conditional,2,n).',2);
        zz = max(reduce(dz.^2)+grid.regularizationVariance,explained+grid.minimumConditionalHeightVariance);
        c.covarianceXYZ = zeros(3,3,n);
        c.covarianceXYZ(1:2,1:2,:) = S;
        c.covarianceXYZ(1:2,3,:) = reshape(cross.',2,1,n);
        c.covarianceXYZ(3,1:2,:) = reshape(cross.',1,2,n);
        c.covarianceXYZ(3,3,:) = reshape(zz,1,1,n);
    end
    cloud = struct('components',c,'dimension',2,'frameCalibration',grid.frameCalibration, ...
        'coordinateFrame',grid.coordinateFrame);
    if any(c.semanticName=="curb")
        cloud = applyCurbBoundaryScatter(cloud,scan.curbBoundary);
    end
    if currentOnly
        cloud.heightEvidence = struct('mean',[mu,z],'covariance',cloud.components.covarianceXYZ, ...
            'available',true(n,1),'scope',"currentAcquisitionOnly");
        cloud.components = rmfield(cloud.components,'covarianceXYZ');
    else
        % Add common pose spread after geometric regularization. Point count
        % cannot shrink a shared odometry error as if it were independent noise.
        q = points.motionScatter(use,:);
        xx = reduce(q(:,1)); xy = reduce(q(:,2)); yy = reduce(q(:,3));
        cloud.components.covariance = cloud.components.covariance+reshape([xx xy xy yy].',2,2,n);
    end
end
