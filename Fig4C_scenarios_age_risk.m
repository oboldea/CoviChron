addpath(genpath(pwd))
close all
clear
clc;
tic;
rng(2);                      % set seed 
%%%%%%%%%%%%%%%%%Projections for the SEIRHS model%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% LOAD DATA AND PARAMETER ESTIMATES
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
load Output/x_e                % load parameter estimates

load Data/pop                % load population 
load Data/cont;              % load contact survery rounds

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% SELECT SUBSAMPLE TO RUN THE MODEL PLUS INITIALIZATIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Initializations
num_risk=3;                     % number of risk groups, high first, then medium, then low
num_times= 24;                  % time series sample size
num_cat=11;                     % number of age categories
num_out= 18;                    % number of state outputs of SEIRHS function for each risk-age group     
num_ens=300;                    % number of ensemble members for EAKF
num_vax  = 2;                   % compartment sets
num_para = 22;
para = x_e(end-num_para+1:end,:,end);

para(end,:) = zeros(1,num_ens); % remove waning
% calculate contacts
contacts= squeeze(cont(end-1,:,:,:,:));
pop0=pop;                       % rename pop to initial population, as pop will be used later to track pop in first and second compartment sets  


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% CALIBRATIONS
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

range   = 750;                          % prior range 
para(end-num_para+1,:)                   =range(1,1)*ones(1,num_ens);
deltac=[1/8;1/3;1/3];                    % median time release from hospital, calibrated

% replicate delta to be num_risk x num_ens x num_cat x num_vax (num_vax is 2,
% number of compartment sets)
delta            = repmat([ones(2,1)*deltac(2);deltac(3);ones(8,1)*deltac(1)],1,num_ens);
% replicate it to be the same for risk groups (format:
% num_risk x num_ens x num_cat)
delta  = repmat(permute(delta,[3 2 1]),num_risk,1,1,2);
VX = zeros(1,num_risk,num_cat); % vaccinated before any wave, set progressive vaccinations to zero
% initialize vaccine effectiveness in the two compartment sets

p1_inf = 0.36*ones(num_cat,num_risk);
p2 =[0.37*ones(7,num_risk);0.51*ones(4,num_risk)];
p2_inf = 1-(1-p2).*(1-p1_inf);

p1_unc_hos = 0.835*ones(num_cat, num_risk);
p1_hos = min(max((p1_unc_hos-p1_inf)./(1-p1_inf),0),1); 

% calcutate age-specific unconditional protection relative to no previous
% infection in a year
p2 = [0.63*ones(7,num_risk);ones(2,1)*[0.73 0.67 0.67]; ones(2,1)*[0.64 0.64 0.69]];
p2_unc_hos = 1-(1-p2).*(1-p1_unc_hos);
p2_hos = min(max((p2_unc_hos-p2_inf)./(1-p2_inf),0),1); 
% approximate percentage vaccination in each age group 2023-2024

v_real = [   0         0         0;
         0         0         0;
         0         0         0;
    0.06    0.03    0.01;
   0.06    0.03    0.01;
     0.06    0.03    0.01;
    0.15    0.09    0.05;
    0.46    0.39    0.36;
    0.65    0.61   0.60;
    0.68    0.62    0.63;
    0.68    0.62    0.63];

% compute GRID AGE-RISK
s1=(0.5:0.05:0.7)'; %70+
s2=[0;s1];
s3=(0.4:0.1:0.6)';  %60-70
s4=[0;s3];
s5=[0;(0.05:0.05:0.15)']; %50-60
s6=s5;
s7 =[0;(0.01:0.02:0.05)']; %20-50
s8=s7;

n1=length(s1);n2=length(s2);n3=length(s3);n4=length(s4);n5=length(s5);n6=length(s6);n7=length(s7);n8=length(s8);
[a1,a2,a3,a4,a5,a6,a7,a8]=ndgrid(1:n1,1:n2,1:n3,1:n4,1:n5,1:n6,1:n7,1:n8);
prod = [s1(a1,:),s2(a2,:),s3(a3,:),s4(a4,:),s5(a5,:),s6(a6,:),s7(a7,:),s8(a8,:)];
prod=sortrows(prod,[1 2 3 4 5 6 7 8]);
nprod=size(prod,1);
prodix=ones(size(prod));
% eliminate scenarios where vaccination in adjacent category is higher
for i=1:nprod
    for j=1:size(prod,2)-1
    if prod(i,j) < prod(i,j+1)
    prodix(i,:)=zeros(1,size(prod,2));
    end
    end
end
prod2=prod.*prodix;
prod2( ~any(prod2,2), : ) = [];
prod2 =[prod2(:,7) prod2(:,8) prod2(:,5) prod2(:,6) prod2(:,3) prod2(:,4) prod2(:,1) prod2(:,2)];
prodix3=ones(size(prod2));
for i=1:size(prod2,1)
    if prod2(i,1) <= prod2(i,2) & prod2(i,2)~=0
    prodix3(i,:)=zeros(1,size(prod2,2));
    end
    if prod2(i,3) <= prod2(i,4) & prod2(i,4)~=0
    prodix3(i,:)=zeros(1,size(prod2,2));
    end
    if prod2(i,5) <= prod2(i,6) & prod2(i,6)~=0
    prodix3(i,:)=zeros(1,size(prod2,2));
    end
    if prod2(i,7) <= prod2(i,8) & prod2(i,8)~=0
    prodix3(i,:)=zeros(1,size(prod2,2));
    end
end
prod3=prod2.*prodix3;
prod3( ~any(prod3,2), : ) = [];
num_scen=size(prod3,1);
scenario=1:1:num_scen;
v_frac =zeros(num_cat,num_risk,num_scen);

for i=1:num_scen
v_frac(4:6,1:2,i) = repmat(prod3(i,1),3,num_risk-1);
v_frac(4:6,3,i) = repmat(prod3(i,2),3,1);
v_frac(7,1:2,i) = repmat(prod3(i,3),1,num_risk-1);
v_frac(7,3,i) = prod3(i,4);
v_frac(8,1:2,i) = repmat(prod3(i,5),1,num_risk-1);
v_frac(8,3,i) = prod3(i,6);
v_frac(9:11,1:2,i) = repmat(prod3(i,7),3,num_risk-1);
v_frac(9:11,3,i) = repmat(prod3(i,8),3,1);
end
% add no vaccination and vaccination in 2023-2024
v_frac2 = cat(3,zeros(num_cat,num_risk,1), v_real);
v_frac = cat(3,v_frac2,v_frac);
num_scen = size(v_frac,3);
% initialize summary data
hos = zeros(num_cat,num_ens,(num_risk+1),num_times,num_vax,num_scen);
inf = zeros(num_cat,num_ens,num_risk+1,num_times,num_vax,num_scen);


parfor i=1:num_scen
    %scenario = i
[hos_temp,inf_temp]= project_burden(contacts,pop0,num_ens,num_out,num_risk,num_cat,VX,delta,para,num_times,p1_inf,p1_hos,p2_inf,p2_hos,v_frac(:,:,i));
 hos(:,:,:,:,:,i) = hos_temp;
 inf(:,:,:,:,:,i) = inf_temp;
end
toc
%load Output/output_scen3
plots_age_risk(inf,hos,num_scen,v_frac,num_ens);

