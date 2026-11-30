function picked = continueFacadePanels(pillars, seedCells, cfg)
% Extend wall proposals along observed vertical panels. Sparse scan rings
% can leave neighboring pillars on the same wall with different statistics.
% Work in horizontal distance along/across each proposed wall. Only real
% nonground returns in supported panel cells can receive a point label.
    xyz=double(pillars.points);
    picked=false(size(xyz,1),1);
    spacing=pillars.pillarGeometry.cellSize(1);
    seeds=seedCells(double(pillars.pointPillarLinIdx));
    if nnz(seedCells)<3
        return
    end
    [votes,angles,rhos]=hough(seedCells);
    peaks=houghpeaks(votes,16,'Threshold',max(3,ceil(.12*max(votes,[],'all'))));
    xy=xyz(:,1:2)-pillars.pillarGeometry.origin;
    for k=1:size(peaks,1)
        normal=[cosd(angles(peaks(k,2)));sind(angles(peaks(k,2)))];
        tangent=[-normal(2);normal(1)];
        across=xy*normal-(rhos(peaks(k,1))+.5*sum(normal))*spacing;
        inBand=abs(across)<=cfg.candidateBandMeters;
        anchors=seeds & abs(across)<=spacing;
        if ~any(anchors),continue;end
        along=xy*tangent;
        lo=min(along(anchors));hi=max(along(anchors));
        if hi-lo<cfg.minAnchorWidthMeters,continue;end
        rows=find(inBand & along>=lo-cfg.maxExtensionMeters & along<=hi+cfg.maxExtensionMeters);
        if isempty(rows),continue;end
        % Separate parallel faces in depth. A connected surface may
        % move to an adjacent depth bin as its local offset changes.
        alongBin=floor((along(rows)-min(along(rows)))/cfg.connectivityCellMeters)+1;
        depthBin=floor((across(rows)+cfg.candidateBandMeters)/(2*cfg.maxPointDistanceMeters))+1;
        dims=[max(alongBin),max(depthBin)];idx=sub2ind(dims,alongBin,depthBin);
        low=reshape(accumarray(idx,xyz(rows,3),[prod(dims),1],@min,Inf),dims);
        high=reshape(accumarray(idx,xyz(rows,3),[prod(dims),1],@max,-Inf),dims);
        populated=false(dims);
        populated(idx)=true;
        low(~populated)=Inf;
        high(~populated)=-Inf;
        upright=high-low>=cfg.minAnchorHeightMeters/2;
        % Require neighboring support along the wall to exclude an
        % isolated vertical shaft in its foreground.
        neighboringDepth=conv2(double(upright),ones(1,3),'same')>0;
        supported=upright & conv2(double(neighboringDepth),ones(3,1),'same')>=2;
        components=bwconncomp(imclose(supported,ones(3,1)),8);
        anchorCells=false(dims);anchorCells(idx(anchors(rows)))=true;
        accept=false(dims);
        for c=1:components.NumObjects
            cells=components.PixelIdxList{c};
            [u,~]=ind2sub(dims,cells);
            owned=cells(anchorCells(cells) & supported(cells));
            if numel(owned)<cfg.minAnchorColumns || (max(u)-min(u)+1)*cfg.connectivityCellMeters<cfg.minComponentWidthMeters
                continue
            end
            [anchorU,~]=ind2sub(dims,owned);
            if (max(anchorU)-min(anchorU))*cfg.connectivityCellMeters>=cfg.minAnchorWidthMeters && ...
                    max(high(owned))-min(low(owned))>=cfg.minAnchorHeightMeters && ...
                    max(high(cells))-min(low(cells))>=cfg.minComponentHeightMeters
                accept(cells)=true;
            end
        end
        % Recessed panels can sit a few depth bins behind the main face.
        % Require local height and neighboring returns along the wall.
        neighborhood=ones(3,1);
        localHigh=imdilate(high,neighborhood);
        localLow=imerode(low,neighborhood);
        panel=populated & (localHigh-localLow>=cfg.minAnchorHeightMeters/2) & ...
            conv2(double(populated),neighborhood,'same')>=2;
        depthRadius=ceil(cfg.candidateBandMeters/(4*cfg.maxPointDistanceMeters));
        alongRadius=ceil(cfg.minAnchorWidthMeters/cfg.connectivityCellMeters);
        attached=imdilate(accept & supported,ones(2*alongRadius+1,2*depthRadius+1));
        retained=(accept & supported) | (attached & panel);
        picked(rows)=picked(rows) | retained(idx);
    end
end
