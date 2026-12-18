% print plots for scenarios by age, the no vaccination scenario and the
% minimum hospitalizations vaccination scenario
function plots_age(inf,hos,num_scen,v_frac,num_ens)
close all
load Data/pop
pop0=pop;
cum_hos=squeeze(mean(squeeze(sum(hos(:,:,4,:,:,:),[1 4 5])),1));
vax_used = (1/sum(pop0,"All"))*squeeze(sum(v_frac.*repmat(pop0,1,1,num_scen),[1,2]))';
vaccine_70_plus = squeeze(v_frac(end,1,:)); % 70+ vaccination rate
% calculate population-weighted average of real scenario vaccination in 70+
vaccine_70_plus(2)=(1/sum(pop0(9:11,:),"all"))*sum((pop0(9:11,:).*v_frac(9:11,:,2)),"all");

% plot vaccination scenarios, eliminate the no vax scenario from the plot
ix1=find(v_frac(8,3,:)==0);
ix1=ix1(2:end); %eliminate the no vaccination scenario
ix_sort=[3:num_scen]; %eliminate the no vaccination scenario and the "2023-2024" vaccination scenario
Smin = 40;     % smallest visible dot
Smax = 1000;    % largest visible dot
v = vax_used(ix_sort);   
v = (v - min(v)) / (max(v) - min(v));   % normalize to [0,1]
dot_sizes = [0 0 Smin + v * (Smax - Smin)]; % add two fake zeros to match dimensions
factor=1000;
figure(1);
 box on
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
colormap('parula'); 
colorbar('Ticks', linspace(0.3, 0.60, 4), 'TickLabels', {'30%', '40%', '50%', '60%'});
ylabel(colorbar, 'Vaccine coverage 70+'); % Update colorbar label
scatter(ix_sort, cum_hos(ix_sort)/factor, dot_sizes(ix_sort), vaccine_70_plus(ix_sort), 'filled','MarkerEdgeColor', 'k', 'LineWidth', 0.5); hold on;
scatter(ix1, cum_hos(1,ix1)/factor, dot_sizes(ix1),vaccine_70_plus(ix1,1),'filled','MarkerEdgeColor', 'k', 'LineWidth', 4); hold on;
% Labels & Title
xlabel('Scenario Number');
ylabel('Cumulative hospitalizations in thousands');

set(gca, 'FontSize', 30, 'LineWidth', 1.2); % Set axis text size and bold lines
% Grid & Formatting
grid on;
ylim([min(cum_hos(ix_sort))-2*factor max(cum_hos(ix_sort))+2*factor]/factor);
% Dummy scatter points for legend (not visible in the plot)
h1 = plot(NaN, NaN, 'ok', 'MarkerSize', 15, 'LineWidth', 4); % Large, thick edge
h2 = plot(NaN, NaN, 'ok', 'MarkerSize', 15, 'LineWidth', 0.5); % small edge

% Create legend
legend([h1, h2], {'No [0,70) year old is vaccinated', 'At least 20% of [60,70) year olds are vaccinated'}, 'Location', 'best');

hold off;
box on;
colormap('parula'); 
cc=colorbar('Ticks', linspace(0.4, 0.65, 6), 'TickLabels', {'40%','45%','50%', '55%', '60%', '65%'},'Direction','reverse');hold on;
cc.Label.String='Vaccine coverage 70+';



%%%%%%%%%%%%%% select no vaccination, real vaccination coverage 2023-2024,
%%%%%%%%%%%%%% and largest number of vaccines scenarios
ix = unique([1,2,find(cum_hos==min(cum_hos))],"stable");
hos2=hos(:,:,:,:,:,ix);
inf2=inf(:,:,:,:,:,ix);
v_frac2 = v_frac(:,:,ix);
num_scen2 = length(ix);
% only to figure out min and max of vaccines used in scenarios other than
% no vaccination
vax_used = (1/sum(pop0,"All"))*squeeze(sum(v_frac2.*repmat(pop0,1,1,num_scen2),[1,2]));


hos_sum = squeeze(sum(hos2(:,:,4,:,:,:),[1,4,5]));
mean_hos_sum1 = mean(hos_sum,1);
hos_sum_diff = (hos_sum -repmat(hos_sum(:,1),1,num_scen2))./repmat(hos_sum(:,1),1,num_scen2);
hos_sum_diff = hos_sum_diff(~any(isnan(hos_sum_diff), 2), :);
mean_hos_sum2 =  -mean(hos_sum_diff,1);
inf_sum = squeeze(sum(inf2(:,:,4,:,:,:),[1,4,5]));
mean_inf_sum1 =mean(inf_sum,1)/sum(pop0,"all");
vax_used = squeeze(sum(v_frac2.*repmat(pop0,1,1,num_scen2),[1,2]));
q1=0.025; q2=0.975;
cum_hos_quantile = zeros(2,num_scen2);
hos_sum1_quantile = zeros(2,num_scen2);
hos_sum2_quantile = zeros(2,num_scen2);
inf_sum1_quantile = zeros(2,num_scen2);
inf_sum2_quantile = zeros(2,num_scen2);
for i=1:num_scen2
hos_sum1_quantile(1,:) = quantile(hos_sum,q1);
hos_sum1_quantile(2,:) = quantile(hos_sum,q2);
hos_sum2_quantile(1,:) = -quantile(hos_sum_diff,q2);
hos_sum2_quantile(2,:) = -quantile(hos_sum_diff,q1);
inf_sum1_quantile(1,:) = quantile(inf_sum,q1)/sum(pop0,"all");
inf_sum1_quantile(2,:) = quantile(inf_sum,q2)/sum(pop0,"all");
inf_sum2_quantile(1,:) = -quantile((inf_sum - repmat(inf_sum(:,1),1,num_scen2))./repmat(inf_sum(:,1),1,num_scen2),q2);
inf_sum2_quantile(2,:) = -quantile((inf_sum - repmat(inf_sum(:,1),1,num_scen2))./repmat(inf_sum(:,1),1,num_scen2),q1);
cum_hos_quantile(1,i) = quantile(squeeze(sum(hos2(:,:,4,:,:,i),[1 4 5])),q1);
cum_hos_quantile(2,i) = quantile(squeeze(sum(hos2(:,:,4,:,:,i),[1 4 5])),q2);
end
% calculate vaccines used to avoid one hospitalization
vax_quant = round(repmat(vax_used',num_ens,1)./(repmat(hos_sum(:,1),1,num_scen2)-hos_sum));
vax_quant=vax_quant(:,2:3);
vax_quant = vax_quant(~any(isinf(vax_quant), 2), :);
vax_used2 = zeros(3,num_scen2-1);
vax_used2(3,:)=mean(vax_quant,1);
vax_used2(1,:)=quantile(vax_quant,q1);
vax_used2(2,:)=quantile(vax_quant,q2);

ix_age= [6,7,8,9];
v_frac3= squeeze(v_frac2(ix_age,1,:));
% replace for real scenario where vaccines differ across high/medium/low
% risk groups
v_frac3(:,2) = sum(v_frac2(ix_age,:,2).*pop0(ix_age,:),2)./sum(pop0(ix_age,:),2);
% calculate vaccination with actual 2023-2024 coverage
v_fracx = zeros(4,3);
v_fracx(1,:) = sum(v_frac2(1:6,:,2).*pop0(1:6,:),1)./sum(pop0(1:6,:),1);
v_fracx(2,:) = sum(v_frac2(7,:,2).*pop0(7,:),1)./sum(pop0(7,:),1);
v_fracx(3,:) = sum(v_frac2(8,:,2).*pop0(8,:),1)./sum(pop0(8,:),1);
v_fracx(4,:) = sum(v_frac2(9:11,:,2).*pop0(9:11,:),1)./sum(pop0(9:11,:),1);
%fidc=fopen('burden.m','wt');
fprintf('--------------------------------------------------------\n');
label1=["Risk","20-50","50-60","60-70","70+","Stat","Total inf/pop","Relative dec. hos","Total","Hosp/pop","Vaccines/hosp avoided","Vaccines/pop"];
fprintf('%s %s %s &%s &%s &%s & %s & %s & %s & %s& %s & %s\n',label1);
lab = ["2.5\%","97.5\%","Mean"];
popt = sum(pop0,"all");
f=1;
for i=1:3
    if i==1
         fprintf('H & %0.2f & %0.2f & %0.2f & %0.2f & %s & %1.2f & %s & %5.0f & %1.4f & %s & %s \n',v_frac3(:,i), lab(3),mean_inf_sum1(:,i),"-",mean_hos_sum1(:,i),f*mean_hos_sum1(:,i)/popt,"-","-");
             j=1;
             fprintf('M & %0.2f & %0.2f & %0.2f & %0.2f & %s & %1.2f & %s & %5.0f & %1.4f & %s & %s \n',v_frac3(:,i), lab(j),inf_sum1_quantile(j,i),"-",hos_sum1_quantile(j,i),f*hos_sum1_quantile(j,i)/popt,"-","-");
             j=2;
             fprintf('L & %0.2f & %0.2f & %0.2f & %0.2f & %s & %1.2f & %s & %5.0f & %1.4f & %s & %s \n',v_frac3(:,i), lab(j),inf_sum1_quantile(j,i),"-",hos_sum1_quantile(j,i),f*hos_sum1_quantile(j,i)/popt,"-","-");
    elseif i==2
       fprintf('H & %0.2f & %0.2f & %0.2f & %0.2f & %s & %1.2f & %1.3f & %5.0f & %1.4f & %6.0f & %1.3f \n',v_fracx(:,1),lab(3),mean_inf_sum1(:,i),mean_hos_sum2(:,i),mean_hos_sum1(:,i),f*mean_hos_sum1(:,i)/popt,vax_used2(3,i-1),vax_used(i)/popt);
             j=1;
       fprintf('M & %0.2f & %0.2f & %0.2f & %0.2f & %s & %1.2f & %1.3f & %5.0f & %1.4f & %6.0f & %s\n',v_fracx(:,2),lab(j),inf_sum1_quantile(j,i),hos_sum2_quantile(j,i),hos_sum1_quantile(j,i),f*hos_sum1_quantile(j,i)/popt,vax_used2(j,i-1),"");
            j=2;
       fprintf('L & %0.2f & %0.2f & %0.2f & %0.2f & %s & %1.2f & %1.3f & %5.0f & %1.4f & %6.0f & %s\n',v_fracx(:,3),lab(j),inf_sum1_quantile(j,i),hos_sum2_quantile(j,i),hos_sum1_quantile(j,i),f*hos_sum1_quantile(j,i)/popt,vax_used2(j,i-1),"");     
    else
       fprintf('H & %0.2f & %0.2f & %0.2f & %0.2f & %s & %1.2f & %1.3f & %5.0f & %1.4f & %6.0f & %1.3f \n',v_frac3(:,i),lab(3),mean_inf_sum1(:,i),mean_hos_sum2(:,i),mean_hos_sum1(:,i),f*mean_hos_sum1(:,i)/popt,vax_used2(3,i-1),vax_used(i)/popt);
             j=1;
       fprintf('M & %0.2f & %0.2f & %0.2f & %0.2f & %s & %1.2f & %1.3f & %5.0f & %1.4f & %6.0f & %s\n',v_frac3(:,i),lab(j),inf_sum1_quantile(j,i),hos_sum2_quantile(j,i),hos_sum1_quantile(j,i),f*hos_sum1_quantile(j,i)/popt,vax_used2(j,i-1),"");
            j=2;
       fprintf('L & %0.2f & %0.2f & %0.2f & %0.2f & %s & %1.2f & %1.3f & %5.0f & %1.4f & %6.0f & %s\n',v_frac3(:,i),lab(j),inf_sum1_quantile(j,i),hos_sum2_quantile(j,i),hos_sum1_quantile(j,i),f*hos_sum1_quantile(j,i)/popt,vax_used2(j,i-1),"");
    end 
end

%fclose(fidc);
