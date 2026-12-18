% transform sero data and calculates implied variances of sero data from
% the 95% CI - raw data from which the survey estimates were computed is
% proprietary and not available
close all;
clear all;
load Data/sero_r1
load Data/sero_r2
load Data/sero_r3
load Data/sero_r4
load Data/sero_r5
load Data/sero_r6
% assume sero is a Gaussian mixture and calculate mixture variances

% draw uniformly to visit areas of parameter space, optimize on grid
nsample = 1000;
p=0.2;
num_sero    =size(sero_r2,1);
var2        =zeros(num_sero,1);
mean2       = sero_r2.mean;
q1_2          = sero_r2.lower;
q2_2         = sero_r2.upper;
num_plot    = ceil(num_sero/4);
for j=1:num_sero
    q1          =sero_r2.lower(j,1);
    q2          =sero_r2.upper(j,1);
    mean        =sero_r2.mean(j,1);
    low1 = (mean-q1)/15;
    low2 = (q2-mean)/15;
    up1 = low1*5; up2=5*low2;
    v0=lhsu([low1;low2],[up1; up2],nsample,2);
    ssr = zeros(nsample,1);
    for i=1:nsample
    ssr(i,1) = mixt(v0(:,i),p,q1,q2);
    end
    [minssr,ix] = min(ssr,[],1);
    vest=v0(:,ix);
    % calculate variance of mixture
    var2(j)= p^2*vest(1)+(1-p)^2*vest(2);
end


% plot data versus draw from mixture distr
% draw from mixture with estimated mean and variances
% hist(y,100);
% hold on;
% xline(mean,'LineWidth',2,'Color','red');
% xline(q1,'LineWidth',2,'Color','red');
% xline(q2,'LineWidth',2,'Color','red');
% sigma = cat(3,permute(vest,[3,2,1]));
% gm = gmdistribution(zeros(2,1),sigma,p*ones(2,1));
% y=zeros(nsample,1);
% for i=1:nsample
% y(i)=mean+random(gm);
% end
% % hold off


% create sero data with means and variances
sero2 = table(sero_r2.age,sero_r2.risk,sero_r2.mean,var2);
sero2 = renamevars(sero2,["Var1","Var2","Var3","Var4"], ...
                 ["age","risk","mean","variance"]);
% calculate ratio mean variance for sero_r2 and input them for sero_r1 and
% sero_r3
% (from low risk category; the two cannot be added as CI cannot be directly
% added, they are not independent)
ix = [1;2;3;4;5;6;8;10;12;14];
mult=100;
ratio = sero2.variance(ix)./sero2.mean(ix);
sero1 = table(sero_r1.age,sero_r1.risk,sero_r1.mean*mult,mult*sero_r1.mean.*ratio);
sero1 = renamevars(sero1,["Var1","Var2","Var3","Var4"], ...
                 ["age","risk","mean","variance"]);
% plot data from approximated normal distribution with variance equal to
% that of the mixture
figure(1)
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
for j=1:size(sero1.mean,1)
subplot(5,2,j)
y=sero1.mean(j)+sqrt(sero1.variance(j))*randn(nsample,1);
y = y(find(y>0));
hist(y,100); hold on;
xline(sero1.mean(j),'LineWidth',2,'Color','red');
xlim([0 6]);
title(strcat('Age: ',sero_r1.age(j),' ',' Risk: ',string(sero_r1.risk(j)))); 
set(gca,'fontsize',20);
end
sgtitle('PICO Seroprevalence Round 1: (Truncated) normal distribution and actual mean','FontSize',20)
set(gca,'fontsize',20);
hold off;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% plot data from approximated normal distribution with variance equal to
% that of the mixture
figure(2)
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
for j=1:num_sero
subplot(5,3,j)
y=mean2(j)+sqrt(var2(j))*randn(nsample,1);
y = y(find(y>0));
hist(y,100); hold on;
xline(mean2(j),'LineWidth',2,'Color','red');
xline(q1_2(j),'LineWidth',2,'Color','red');
xline(q2_2(j),'LineWidth',2,'Color','red');
xlim([0 6]);
title(strcat('Age: ',sero_r2.age(j),' ',' Risk: ',string(sero_r2.risk(j)))); 
set(gca,'fontsize',20);
end
sgtitle('PICO Seroprevalence Data Round 3: (Truncated) normal distribution, actual mean and 2.5% and 97.5% quantiles','FontSize',20);
set(gca,'fontsize',20);
hold off;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
sero3 = table(sero_r3.age,sero_r3.risk,sero_r3.mean*mult,mult*sero_r3.mean.*ratio);
sero3 = renamevars(sero3,["Var1","Var2","Var3","Var4"], ...
                 ["age","risk","mean","variance"]);
% plot data from approximated normal distribution with variance equal to
% that of the mixture
figure(3)
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
for j=1:size(sero3.mean,1)
subplot(5,2,j)
y=sero3.mean(j)+sqrt(sero3.variance(j))*randn(nsample,1);
y = y(find(y>0));
xlim([0 8]);
hist(y,100); hold on;
xline(sero3.mean(j),'LineWidth',2,'Color','red');
title(strcat('Age: ',sero_r3.age(j),' ',' Risk: ',string(sero_r3.risk(j)))); 
set(gca,'fontsize',20);

end
sgtitle('PICO Seroprevalence Round 3: (Truncated) normal distribution and actual mean','FontSize',20);
set(gca,'fontsize',20);
hold off;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% select from round 4 onwards the second category, infected and vaccinated
% draw uniformly to visit areas of parameter space, optimize on grid
p=0.2;
load Data/sero_r4
num_sero    =size(sero_r4,1);
var        =zeros(num_sero,1);
mean       = sero_r4.mean_1;
q1          = sero_r4.lower_1;
q2         = sero_r4.upper_1;
num_plot    = ceil(num_sero/4);
for j=1:num_sero
    low1 = (q2-mean)/10;
    low2 = (q2-mean)/10;
    up1 = low1*10; up2=10*low2;
    v0=lhsu([low1;low2],[up1; up2],nsample,2);
    ssr = zeros(nsample,1);
    for i=1:nsample
    ssr(i,1) = mixt(v0(:,i),p,q1(j),q2(j));
    end
    [minssr,ix] = min(ssr,[],1);
    vest=v0(:,ix);
    % calculate variance of mixture
    var(j)= p^2*vest(1)+(1-p)^2*vest(2);
end
sero4 = table(sero_r4.age,sero_r4.risk,sero_r4.mean_1,var);
sero4 = renamevars(sero4,["Var1","Var2","Var3","Var4"], ...
                 ["age","risk","mean","variance"]);
figure(4)
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
for j=1:15
subplot(5,3,j)
y=sero4.mean(j)+sqrt(sero4.variance(j))*randn(nsample,1);
y = y(find(y>0));
hist(y,100); hold on;
xline(sero4.mean(j),'LineWidth',2,'Color','red');
xline(q1(j),'LineWidth',2,'Color','red');
xline(q2(j),'LineWidth',2,'Color','red');
title(strcat('Age: ',sero4.age(j),' ',' Risk: ',string(sero4.risk(j)))); 
set(gca,'fontsize',20);

end
sgtitle('PICO Seroprevalence Round 4: (Truncated) normal distribution, actual mean and 2.5% and 97.5% quantiles','FontSize',20);
set(gca,'fontsize',20);
hold off;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% round 5
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
p=0.2;
num_sero    =size(sero_r5,1);
var        =zeros(num_sero,1);
mean       = sero_r5.mean_1;
q1          = sero_r5.lower_1;
q2         = sero_r5.upper_1;
num_plot    = ceil(num_sero/4);
for j=1:num_sero
    % take only upper quantile as variance, seach on grid
    low1 = (q2(j)-mean(j))/10;
    low2 = (q2(j)-mean(j))/10;
    up1 = low1*10; up2=10*low2;
    v0=lhsu([low1;low2],[up1; up2],nsample,2);
    ssr = zeros(nsample,1);
    for i=1:nsample
    ssr(i,1) = mixt(v0(:,i),p,q1(j),q2(j));
    end
    [minssr,ix] = min(ssr,[],1);
    vest=v0(:,ix);
    % calculate variance of mixture
    var(j)= p^2*vest(1)+(1-p)^2*vest(2);
end
sero5 = table(sero_r5.age,sero_r5.risk,sero_r5.mean_1,var);
sero5 = renamevars(sero5,["Var1","Var2","Var3","Var4"], ...
                 ["age","risk","mean","variance"]);
figure(5)
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
for j=1:15
subplot(5,3,j)
y=sero5.mean(j)+sqrt(sero5.variance(j))*randn(nsample,1);
y = y(find(y<100));
hist(y,100); hold on;
xline(sero5.mean(j),'LineWidth',2,'Color','red');
xline(q1(j),'LineWidth',2,'Color','red');
xline(q2(j),'LineWidth',2,'Color','red');
title(strcat('Age: ',sero5.age(j),' ',' Risk: ',string(sero5.risk(j)))); 
set(gca,'fontsize',20);

end
sgtitle('PICO Seroprevalence Round 5: (Truncated) normal distribution, actual mean and 2.5% and 97.5% quantiles','FontSize',20);
set(gca,'fontsize',20);
hold off;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% round 6
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
p=0.2;
num_sero    =size(sero_r6,1);
var        =zeros(num_sero,1);
mean       = sero_r6.mean_1;
q1          = sero_r6.lower_1;
q2         = sero_r6.upper_1;
num_plot    = ceil(num_sero/4);
for j=1:num_sero
    % take only upper quantile as variance, seach on grid
    low1 = (mean(j)-q1(j))/10;
    low2 = (q2(j)-mean(j))/10;
    up1 = low1*10; up2=10*low2;
    v0=lhsu([low1;low2],[up1; up2],nsample,2);
    ssr = zeros(nsample,1);
    for i=1:nsample
    ssr(i,1) = mixt(v0(:,i),p,q1(j),q2(j));
    end
    [minssr,ix] = min(ssr,[],1);
    vest=v0(:,ix);
    % calculate variance of mixture
    var(j)= p^2*vest(1)+(1-p)^2*vest(2);
end
sero6 = table(sero_r6.age,sero_r6.risk,sero_r6.mean_1,var);
sero6 = renamevars(sero6,["Var1","Var2","Var3","Var4"], ...
                 ["age","risk","mean","variance"]);
figure(6)
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
for j=1:15
subplot(5,3,j)
y=sero6.mean(j)+sqrt(sero6.variance(j))*randn(nsample,1);
y = y(find(y<100));
hist(y,100); hold on;
xline(sero6.mean(j),'LineWidth',2,'Color','red');
xline(q1(j),'LineWidth',2,'Color','red');
xline(q2(j),'LineWidth',2,'Color','red');
title(strcat('Age: ',sero6.age(j),' ',' Risk: ',string(sero6.risk(j)))); 
set(gca,'fontsize',20);
end
sgtitle('PICO Seroprevalence Round 6: (Truncated) normal distribution, actual mean and 2.5% and 97.5% quantiles','FontSize',20);
hold off;
sero1.sample = sero_r1.sample;
sero2.sample = sero_r2.sample;
sero3.sample = sero_r3.sample;
sero4.sample = sero_r4.sample;
sero5.sample = sero_r5.sample;
sero6.sample = sero_r6.sample;
%save("sero1.mat","sero1"); 
%save("sero2.mat","sero2"); 
%save("sero3.mat","sero3"); 
%save("sero4.mat","sero4"); 
%save("sero5.mat","sero5"); 
%save("sero6.mat","sero6"); 