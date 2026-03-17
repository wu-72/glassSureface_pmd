function [pv, rmsv, outRes] = get_ResidualRMSPV1(Z_reconstruction, Z_true)
% Last updated in 2018-08-07.
    outRes = Z_reconstruction-Z_true;
    vecRes = outRes(:);
    vecRes(isnan(vecRes)) = [];
    pv = max(vecRes) - min(vecRes);
    rmsv =sqrt(mean((vecRes-mean(vecRes)).^2));
end