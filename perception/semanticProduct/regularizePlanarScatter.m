function [covariance, inverseCovariance, determinant, logNormalization] = ...
        regularizePlanarScatter(covarianceXX, covarianceXY, covarianceYY, cfg)
% regularizePlanarScatter: Bound covariance eigenvalues and cache inverse and
% normalization terms required by NDT matching.
    % Spectral clipping of symmetric 2-by-2 matrices in one batch. The
    % eigenprojector formula avoids per-component eig, inverse and det calls.
    a = covarianceXX(:); b = covarianceXY(:); d = covarianceYY(:);
    a(~isfinite(a)) = 0; b(~isfinite(b)) = 0; d(~isfinite(d)) = 0;
    a = a + cfg.regularizationVariance; d = d + cfg.regularizationVariance;
    center = (a+d)./2; halfDifference = (a-d)./2;
    radius = hypot(halfDifference,b);
    upper = min(max(center+radius,cfg.minCovarianceEigenvalue),cfg.maxCovarianceEigenvalue);
    lower = min(max(center-radius,cfg.minCovarianceEigenvalue),cfg.maxCovarianceEigenvalue);
    clippedCenter = (upper+lower)./2;
    scale = zeros(size(radius));
    distinct = radius>0;
    scale(distinct) = (upper(distinct)-lower(distinct))./(2.*radius(distinct));
    xx = clippedCenter + scale.*halfDifference;
    yy = clippedCenter - scale.*halfDifference;
    xy = scale.*b;
    covariance = reshape([xx,xy,xy,yy].',2,2,[]);
    determinant = xx.*yy-xy.*xy;
    inverseCovariance = reshape([yy,-xy,-xy,xx].'./determinant.',2,2,[]);
    logNormalization = -log(2*pi)-0.5.*log(determinant);
end
