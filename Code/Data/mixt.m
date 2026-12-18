% generate a mixture of normals with two different variances and particular
% upper 2.5% and 97.5% quantiles
function out = mixt(v,p,q1,q2)
sigma = zeros(1,1,2);
sigma(:,:,1) = v(1,1);
sigma(:,:,2) = v(2,1);
gm = gmdistribution(zeros(2,1),sigma,p*ones(2,1));
out1 = cdf(gm,q1)-0.025;
out2 = cdf(gm,q2)-0.975;
out = out1.^2+out2.^2;
