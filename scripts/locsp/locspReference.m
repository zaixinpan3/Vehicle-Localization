function [pose,valid] = locspReference(data,t)
% ENU base-link reference from bracketing solution-good INSPVA packets.
    if nargin<2,t=data.scans(:,1);end
    r=data.reference;
    [a,b,f,valid]=observerInternal.frameBrackets(r(:,1),t,.25);
    valid=valid & r(a,6)==3 & r(b,6)==3;
    x=(1-f).*r(a,2:4)+f.*r(b,2:4);
    yaw=r(a,5)+f.*atan2(sin(r(b,5)-r(a,5)),cos(r(b,5)-r(a,5)));
    off=data.insOffset;
    pose=[x(:,1)-cos(yaw)*off(1)+sin(yaw)*off(2), ...
        x(:,2)-sin(yaw)*off(1)-cos(yaw)*off(2),yaw,x(:,3)-off(3)];
    valid=valid & all(isfinite(pose),2);
    pose(~valid,:)=NaN;
end
