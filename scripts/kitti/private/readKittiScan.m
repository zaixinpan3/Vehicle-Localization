function xyz=readKittiScan(folder,id,T)
    path=fullfile(folder,'velodyne_points','data',sprintf('%010d.bin',id));f=fopen(path,'rb');
    assert(f>=0,'VehicleLocalization:MissingKittiScan','Missing scan %s.',path);cleanup=onCleanup(@()fclose(f));
    raw=fread(f,[4,Inf],'single=>double').';xyz=raw(:,1:3)*T(1:3,1:3).'+T(1:3,4).';
end
