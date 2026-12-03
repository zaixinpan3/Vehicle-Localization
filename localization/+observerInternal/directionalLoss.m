function loss=directionalLoss(inputs,theta)
% Diagonal of the regional loss in scaled X, Y and heading chain coordinates.
    partial=double(inputs.allowPartialPlanarBlocks);
    delta=0.5*inputs.headingRadiusRad^2*(partial+ ...
        (inputs.iss.maximumSpeed/(2*theta))^2+(inputs.iss.maximumAcceleration/(2*theta^2))^2);
    pose=inputs.mapCurvatureLoss;
    derivative=partial*delta;
    loss=[pose;derivative;derivative;pose;derivative;derivative;pose+delta;0];
end
