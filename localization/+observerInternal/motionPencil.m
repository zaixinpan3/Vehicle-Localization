function [base,linear,quadratic]=motionPencil(P,psi,position,heading,coupling,omega,theta,mask,budget)
% Lift the translation and heading inequality on the normalized rate interval.
    drift=observerInternal.translationDriftForm(P,0,0);
    if nargout>1
        linear=blkdiag(drift-observerInternal.translationDriftForm(P,omega,0),zeros(4));
        quadratic=blkdiag(drift-observerInternal.translationDriftForm(P,0,omega^2),zeros(4));
    end
    U=coupling*blkdiag(P(:,3),P(:,3));
    Q=diag(repmat([position;-budget(2:3)],2,1))-drift;
    yaw=-2*psi(1,2)+2*mask(5)/theta;
    base=[Q,zeros(6,2),U;zeros(2,6),(heading-budget(1))*eye(2),psi(1,1)*eye(2); ...
        U.',psi(1,1)*eye(2),yaw*eye(2)];
end
