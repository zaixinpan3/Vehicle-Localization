function frame=mountDowntownReferenceFrame(frame,perceptionToNative)
% Convert a deskewed native Ouster scan to mount axes before pillarization.
% Reference poses use the native sensor axes. The inverse of this operation
% maps selected returns and Gaussian moments back into those pose coordinates.
    xyz=double([frame.x(:),frame.y(:),frame.z(:)])*perceptionToNative.rotation;
    dims=size(frame.x);
    frame.x=reshape(cast(xyz(:,1),'like',frame.x),dims);
    frame.y=reshape(cast(xyz(:,2),'like',frame.y),dims);
    frame.z=reshape(cast(xyz(:,3),'like',frame.z),dims);
end
