function fig=showKittiMappingFrames(datasetFolder)
% Step through the fine point masks used before map thinning and aggregation.
    root=setupVehicleLocalization();
    if nargin==0
        datasetFolder=fullfile(root,'data','raw','KITTI','2011_09_26','2011_09_26_drive_0005_sync');
    end
    packets=dir(fullfile(datasetFolder,'oxts','data','*.txt'));
    ids=sort(str2double(erase(string({packets.name}),'.txt')));
    ids=ids(mod(ids,2)==1);
    assert(~isempty(ids),'No mapping acquisitions in this KITTI drive.');
    transform=inv(readKittiCalibration(fullfile(fileparts(datasetFolder),'calib_imu_to_velo.txt')));
    cfg=perceptionConfig("KITTI","offline");names=cfg.featureNames;
    index=1;[xyz,features]=readFrame(index);
    fig=figure('Name','KITTI | Mapping perception','NumberTitle','off','WindowStyle','normal', ...
        'Position',[70 90 1350 820],'Color',[.055 .065 .08]);
    ax=axes(fig,'Position',[.06 .15 .90 .77]);
    pcshow(xyz,[.39 .44 .50],'Parent',ax,'MarkerSize',7,'VerticalAxis','Z','VerticalAxisDir','Up');
    raw=findobj(ax,'Type','scatter');assert(isscalar(raw),'Expected one raw point-cloud plot.');
    hold(ax,'on'); colors=struct('pole',[1 .16 .70],'facade',[.04 .84 .81]); handles=gobjects(size(names));
    for c=1:numel(names)
        handles(c)=scatter3(ax,NaN,NaN,NaN,13,colors.(names(c)),'filled');
    end
    axis(ax,'equal');xlim(ax,[-25 35]);ylim(ax,[-23 23]);zlim(ax,[-4 9]);view(ax,[-80 43]);
    xlabel(ax,'Forward (m)');ylabel(ax,'Left (m)');zlabel(ax,'Up (m)');
    frameLabel=uicontrol(fig,'Style','text','Units','normalized', ...
        'Position',[.02 .027 .35 .047],'BackgroundColor',fig.Color, ...
        'ForegroundColor','white','FontWeight','bold','HorizontalAlignment','left');
    prev=uicontrol(fig,'Style','pushbutton','String','Previous','Units','normalized', ...
        'Position',[.38 .027 .11 .052],'Callback',@(~,~)step(-1));
    next=uicontrol(fig,'Style','pushbutton','String','Next frame  >','Units','normalized', ...
        'Position',[.50 .027 .13 .052],'Callback',@(~,~)step(1));
    uicontrol(fig,'Style','pushbutton','String','Pick XYZ','Units','normalized', ...
        'Position',[.67 .027 .10 .052],'Callback',@(~,~)datacursormode(fig,'on'));
    uicontrol(fig,'Style','pushbutton','String','Rotate','Units','normalized', ...
        'Position',[.78 .027 .10 .052],'Callback',@(~,~)rotate3d(fig,'on'));
    cursor=datacursormode(fig);
    cursor.SnapToDataVertex='on';
    cursor.UpdateFcn=@pointTip;
    set([raw;handles(:)],'HitTest','on','PickableParts','visible');
    update();datacursormode(fig,'on');figure(fig);

    function lines=pointTip(~,event)
        lines=[{sprintf('Raw frame %010d',ids(index))}; ...
            cellstr(compose('%s = %.4f m',["X";"Y";"Z"],event.Position(:)))];
    end

    function [points,masks]=readFrame(k)
        packet=readmatrix(fullfile(datasetFolder,'oxts','data',sprintf('%010d.txt',ids(k))));
        body=readKittiScan(datasetFolder,ids(k),transform);
        points=body*kittiTiltRotation(packet(4),packet(5)).';
        frame=struct('x',points(:,1),'y',points(:,2),'z',points(:,3));
        result=perceiveFrame(frame,cfg);masks=result.featureMasks;
    end

    function step(direction)
        requested=index+direction;
        if requested<1 || requested>numel(ids),return;end
        set([prev,next],'Enable','off'); drawnow limitrate nocallbacks;
        try
            [xyz,features]=readFrame(requested);index=requested;
            update();
        catch err
            enableButtons();rethrow(err);
        end
    end

    function enableButtons()
        states={'off','on'}; prev.Enable=states{1+(index>1)};
        next.Enable=states{1+(index<numel(ids))};
    end

    function update()
        removeAllDataCursors(cursor);
        raw.PointCloud=pointCloud(xyz);
        set(raw,'XData',xyz(:,1),'YData',xyz(:,2),'ZData',xyz(:,3),'CData',[.39 .44 .50]);
        labels=strings(size(names));
        for c=1:numel(names)
            v=xyz(features.(names(c)),:);
            set(handles(c),'XData',v(:,1),'YData',v(:,2),'ZData',v(:,3));
            labels(c)=sprintf('%s (%d)',names(c),size(v,1));
        end
        legend(ax,handles,labels,'Location','northeast','TextColor','white','Color',[.06 .07 .09]);
        title(ax,sprintf('KITTI  |  Mapping scan %010d  |  %d / %d',ids(index),index,numel(ids)),'Color','white');
        frameLabel.String=sprintf('Raw frame %010d   |   Map %d / %d',ids(index),index,numel(ids));
        enableButtons();drawnow;
    end
end
