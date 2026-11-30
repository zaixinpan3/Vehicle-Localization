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
    planar=false(n,1);diffuse=false(n,1);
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
            diffuse(k)=variance(1)>panel.maxPointDistanceMeters^2 && ...
                abs(normal(3))>sind(seedFit.maximumNormalAngleDegrees);
            planar(k)=numel(ids)>=panel.minAnchorPoints && ...
                variance(1)<=(panel.maxPointDistanceMeters/2)^2 && ...
                variance(2)>=(2*panel.maxPointDistanceMeters)^2 && ...
                abs(normal(3))<=sind(seedFit.maximumNormalTiltDegrees);
            normals(k,:)=normal.';
            offset(k)=center*normal;
        end
    end
    % Decline a diffuse patch only when a gap separates its own short
    % height interval from a supported vertical interval in the same area.
    suspect=find(diffuse & accumarray(group,double(selected),[n 1],@max)>0);
    if ~isempty(suspect)
        xyTree=KDTreeSearcher(xyz(:,1:2));
        columns=rangesearch(xyTree,centers(suspect,1:2),seedFit.supportRadiusMeters,'SortIndices',false);
        for j=1:numel(suspect)
            k=suspect(j);
            heights=sort(xyz(columns{j},3));
            edges=[1;find(diff(heights)>panel.connectivityCellMeters)+1;numel(heights)+1];
            lower=heights(edges(1:end-1));
            upper=heights(edges(2:end)-1);
            [~,layer]=min(max(lower-centers(k,3),centers(k,3)-upper));
            spans=upper-lower;
            diffuse(k)=spans(layer)<panel.minAnchorHeightMeters/2 && ...
                any(spans>=panel.minAnchorHeightMeters/2);
        end
        selected=selected & ~diffuse(group);
    end
    % A thin local patch must extend in both width and height before it
    % can contribute a new surface. Keep only measured inliers.
    strong=find(planar);
    if isempty(strong),return;end
    labels=pcsegdist(pointCloud(single(bins(strong,:))),sqrt(3)+1e-4);
    for label=1:max(labels)
        cells=strong(labels==label);
        span=max(centers(cells,:),[],1)-min(centers(cells,:),[],1);
        planar(cells)=hypot(span(1),span(2))>=panel.minAnchorWidthMeters && ...
            span(3)>=panel.minAnchorHeightMeters/2;
    end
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
