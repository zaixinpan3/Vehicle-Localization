function R=kittiTiltRotation(roll,pitch)
    Rx=[1,0,0;0,cos(roll),-sin(roll);0,sin(roll),cos(roll)];
    Ry=[cos(pitch),0,sin(pitch);0,1,0;-sin(pitch),0,cos(pitch)];R=Ry*Rx;
end
