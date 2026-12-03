function H=translationDriftForm(P,x)
% Symmetric drift form for the two Cartesian chains at scaled yaw rate x.
    A=[0,1,0;0,0,1;0,x^2,0];
    turn=diag([0,0,2*x]);
    product=blkdiag(P,P)*[A,-turn;turn,A];
    H=product+product.';
end
