function H=translationDriftForm(P,x,squaredRate)
% Symmetric drift form for the two Cartesian chains at scaled yaw rate x.
    if nargin<3,squaredRate=x^2;end
    A=[0,1,0;0,0,1;0,squaredRate,0];
    turn=diag([0,0,2*x]);
    product=blkdiag(P,P)*[A,-turn;turn,A];
    H=product+product.';
end
