function selected = refineFacadePanelSupport(grid, seeds, selected, panel, seedFit)
% Check wall support at the return's elevation. An XY pillar can contain
% both a wall and disconnected clutter above it.
    xyz=double(grid.points);
    nearSeed=imdilate(seeds,true(3));
    eligible=selected | nearSeed(grid.pointPillarLinIdx);
    if ~any(eligible),return;end
    spacing=grid.pillarGeometry.cellSize(1);
    [bins,~,group]=unique(floor(xyz/spacing),'rows');
    n=size(bins,1);
    count=accumarray(group,1,[n 1]);
    sums=zeros(n,3);
    for axis=1:3
        sums(:,axis)=accumarray(group,xyz(:,axis),[n 1]);
    end
    centers=sums./count;
    indices=unique(group(eligible));
    tree=KDTreeSearcher(xyz);
    selected=confirmPanelReturns(xyz,group,centers,selected,panel,seedFit,spacing,tree);
    planar=false(n,1);
    normals=zeros(n,3);offset=zeros(n,1);
    for start=1:256:numel(indices)
        idx=indices(start:min(start+255,end));
        neighbors=rangesearch(tree,centers(idx,:),seedFit.supportRadiusMeters,'SortIndices',false);
        for j=1:numel(idx)
            ids=neighbors{j};
            if numel(ids)<seedFit.minimumPoints,continue;end
            patch=xyz(ids,:);
            center=mean(patch,1);
            [basis,variance]=eig(cov(patch,1),'vector');
            [variance,order]=sort(variance);
            normal=basis(:,order(1));
            k=idx(j);
            planar(k)=numel(ids)>=panel.minAnchorPoints && ...
                variance(1)<=(panel.maxPointDistanceMeters/2)^2 && ...
                variance(2)>=(2*panel.maxPointDistanceMeters)^2 && ...
                abs(normal(3))<=sind(seedFit.maximumNormalTiltDegrees);
            normals(k,:)=normal.';
            offset(k)=center*normal;
        end
    end
    % A thin local patch must extend in both width and height before it
    % can contribute a new surface. Keep only measured inliers.
    strong=find(planar);
    if isempty(strong),return;end
    labels=pcsegdist(pointCloud(single(bins(strong,:))),sqrt(3)+1e-4);
    planar(strong)=spansWall(labels,centers(strong,:),panel);
    % A verified fit also covers its observed neighbors across cell edges.
    strong=find(planar);
    for start=1:256:numel(strong)
        idx=strong(start:min(start+255,end));
        neighbors=rangesearch(tree,centers(idx,:),seedFit.supportRadiusMeters,'SortIndices',false);
        for j=1:numel(idx)
            rows=neighbors{j};
            k=idx(j);
            inlier=abs(xyz(rows,:)*normals(k,:).'-offset(k))<=panel.maxPointDistanceMeters;
            selected(rows(inlier))=true;
        end
    end
end

function kept = confirmPanelReturns(xyz,group,centers,proposed,panel,seedFit,spacing,tree)
% A continued XY column can contain several surfaces. Fit near each
% occupied 3D cell. A majority of the full nonground neighborhood must
% agree with the plane, including returns outside the proposal.
    kept=false(size(proposed));
    if nnz(proposed)<seedFit.minimumPoints,return;end
    occupied=unique(group(proposed));
    tolerance=panel.maxPointDistanceMeters;
    support=cell(numel(occupied),1);
    for start=1:256:numel(occupied)
        cells=occupied(start:min(start+255,end));
        neighbors=rangesearch(tree,centers(cells,:),panel.minAnchorWidthMeters,'SortIndices',false);
        for j=1:numel(cells)
            raw=neighbors{j};
            members=raw(proposed(raw));
            if numel(members)<seedFit.minimumPoints,continue;end
            wall=xyz(members,:);
            xy=wall(:,1:2);
            [axesXY,spread]=eig(cov(xy,1),'vector');
            [~,minor]=min(spread);
            depth=xy*axesXY(:,minor);
            core=wall(abs(depth-median(depth))<=tolerance,:);
            if size(core,1)<seedFit.minimumPoints
                continue
            end
            [basis,variance]=eig(cov(core,1),'vector');
            [variance,order]=sort(variance);
            normal=basis(:,order(1));
            if variance(2)>=(2*tolerance)^2 && ...
                    abs(normal(3))<=sind(seedFit.maximumNormalAngleDegrees)
                k=cells(j);
                anchor=mean(core,1);
                rawDistance=abs((xyz(raw,:)-anchor)*normal);
                if nnz(rawDistance<=tolerance)<=numel(raw)/2,continue;end
                if abs((centers(k,:)-anchor)*normal)>tolerance,continue;end
                points=raw(rawDistance<=tolerance);
                support{start+j-1}=points(:);
            end
        end
    end
    % A single accidental fit can cover a broad set of returns. The fit
    % centers themselves must trace a connected surface before publication.
    valid=~cellfun(@isempty,support);
    if ~any(valid),return;end
    sites=centers(occupied(valid),:);
    support=support(valid);
    labels=pcsegdist(pointCloud(sites),panel.connectivityCellMeters+spacing);
    supported=spansWall(labels,sites,panel);
    kept(vertcat(support{supported}))=true;
end

function supported = spansWall(labels,centers,panel)
    span=zeros(max(labels),3);
    for dim=1:3
        span(:,dim)=accumarray(labels,centers(:,dim),[],@max)- ...
            accumarray(labels,centers(:,dim),[],@min);
    end
    wide=hypot(span(:,1),span(:,2))>=panel.minAnchorWidthMeters;
    tall=span(:,3)>=panel.minAnchorHeightMeters/2;
    supported=wide(labels) & tall(labels);
end
