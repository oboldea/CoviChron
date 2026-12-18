% Table 1
addpath(genpath(pwd))
close all
clear
clc;
tic
load Data/pop % load population  
[num_cat,num_risk]=size(pop);
frac_pop=pop./repmat(sum(pop,2),1,num_risk);
frac_tot = sum(pop,2)./sum(pop,"all");

fprintf('--------------------------------------------------------\n');
label1=["Age","$[0,5)$","$[5,10)$", "$[10,20)$", "$[20,30)$", "$[30,40)$","$[40,50)$","$[50,60)$","$[60,70)$","$[70,80)$","$[80,90)$","$90+$","All"];
fprintf('%s &%s &%s &%s &%s & %s & %s & %s & %s& %s & %s & %s & %s\n',label1);
lab = ["2.5\%","97.5\%","Mean"];
for i=1:num_risk
    if i==1 | i==2
         fprintf('  & %0.3f & %0.3f & %0.3f & %0.3f & %0.3f & %0.3f & %0.3f & %0.3f & %0.3f  & %0.3f& %0.3f& %0.3f\n',frac_pop(:,i),frac_tot(i));
    else
     fprintf('  & %0.3f&  %0.3f & %0.3f & %0.3f & %0.3f & %0.3f & %0.3f & %0.3f & %0.3f  & %0.3f& %0.3f& %0.3f\n',sum(frac_pop,2)-sum(frac_pop(:,1:2),2),sum(frac_tot)-frac_tot(1)-frac_tot(2));
    end
end
