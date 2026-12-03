function [loss,gram,budget]=directionalLoss(inputs,theta,budget)
% Motion budgets are ordered as heading, planar velocity and acceleration.
    partial=double(inputs.allowPartialPlanarBlocks);
    speed=inputs.iss.maximumSpeed/(2*theta);
    acceleration=inputs.iss.maximumAcceleration/(2*theta^2);
    scale=inputs.headingRadiusRad^2/(2*theta);
    blocks=[speed,partial,0;acceleration,0,partial];
    gram=scale*(blocks.'*blocks);
    if nargin<3
        delta=scale*(speed^2+acceleration^2+partial);
        budget=delta*[1;partial;partial];
    end
    pose=inputs.mapCurvatureLoss;
    loss=[pose;budget(2:3);pose;budget(2:3);pose+budget(1);0];
end
