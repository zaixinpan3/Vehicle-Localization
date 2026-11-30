function selected=exposedPoleShafts(grid,seeds,cfg)
% Follow the measured axis across pillar boundaries. An exposed run must
% dominate its neighborhood at the same elevations and pass pole validation.
    xyz=double(grid.points);
    selected=false(size(xyz,1),1);
    ids=grid.pointPillarLinIdx;
    shape=cfg.pointShape;
    ctx=cfg.context;
    layer=cfg.heightResolution;
    for cellId=find(seeds).'
        seed=xyz(ids==cellId,:);
        center=mean(seed,1);
        z=seed(:,3)-center(3);
        slope=(z.'*(seed(:,1:2)-center(1:2)))/(z.'*z);
        bottom=min(seed(:,3))-layer;
        top=max(seed(:,3))+layer;
        axisReach=max(abs([bottom top]-center(3)))*norm(slope);
        around=find(abs(xyz(:,1)-center(1))<=ctx.lateralAttachment.contextRadiusMeters+axisReach & ...
            abs(xyz(:,2)-center(2))<=ctx.lateralAttachment.contextRadiusMeters+axisReach & ...
            xyz(:,3)>=bottom & xyz(:,3)<=top);
        p=xyz(around,:);
        distance=vecnorm(p(:,1:2)-(center(1:2)+(p(:,3)-center(3))*slope),2,2);
        bin=floor((p(:,3)-bottom)/layer)+1;
        near=distance<=ctx.contextRadiusMeters;
        core=distance<=ctx.coreRadiusMeters;
        total=accumarray(bin,double(near));
        count=accumarray(bin,double(core));
        exposed=count>=cfg.slice.minimumLayerPoints & count>=cfg.slice.minimumMeanRatio*total;
        edges=diff([false;exposed;false]);
        first=find(edges==1);last=find(edges==-1)-1;
        for j=1:numel(first)
            levels=first(j):last(j);
            if sum(count(levels))<cfg.denseRecovery.minObjectToContextPointRatio*sum(total(levels)),continue;end
            rows=around(core & bin>=first(j) & bin<=last(j));
            if numel(rows)<cfg.exposedShaftMinimumPoints || ...
                    max(xyz(rows,3))-min(xyz(rows,3))<shape.minHeightMeters,continue;end
            label=ones(numel(rows),1);
            keep=validateDowntownPoleShape(xyz(rows,:),label,shape);
            if all(keep) && all(validateDowntownPoleContext(xyz(rows,:),rows,label,p,around,ctx))
                selected(rows)=true;
            end
        end
    end
end
