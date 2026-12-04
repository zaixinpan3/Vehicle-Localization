function [gram,present,partial]=motionBudgetGram(mask,speed,theta,radius)
% Remainder Gram in heading, velocity and acceleration error coordinates.
    present=[any(mask(1:2));any(mask(3:4))];
    partial=[xor(mask(1),mask(2));xor(mask(3),mask(4))];
    rows=[speed.*present/2,diag(double(partial))];
    gram=radius^2/(2*theta)*(rows.'*rows);
end
