function [pv, rmsv, outRes] = get_ResidualRMSPV(Z_reconstruction, Z_true)
% Last updated in 2018-08-07.
    outRes = Z_reconstruction-Z_true;
    vecRes = outRes(:);
    vecRes(isnan(vecRes)) = [];
    pv = max(vecRes) - min(vecRes);
    rmsv = rms(vecRes-mean(vecRes));
end