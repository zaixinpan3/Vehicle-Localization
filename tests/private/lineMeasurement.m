function [packet,residual,J]=lineMeasurement(points,map,normals,pose,weights)
% Synthetic point-to-line cost for the matched-injection tests.
    R=[cos(pose(3)),-sin(pose(3));sin(pose(3)),cos(pose(3))];
    residual=sum(normals.*(points*R.'+pose(1:2).'-map),2);
    derivative=points*(R*[0,-1;1,0]).';
    J=[normals,sum(normals.*derivative,2)];
    weighted=J.'.*weights(:).';
    packet=struct('gradient',weighted*residual,'gram',weighted*J,'linearizationPose',pose);
end
