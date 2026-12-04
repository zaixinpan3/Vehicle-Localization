function extra=motionCreditDiagonal(mask,speed,theta,eta,cost)
% Diagonal contribution of the retained motion rows and their heading cost.
    credit=[0;eta(1)*mask(1);eta(2)*mask(3);0;eta(1)*mask(2);eta(2)*mask(4)];
    extra=(2/theta)*[credit;-sum(speed.^2.*cost)*ones(2,1);zeros(2,1)];
end
