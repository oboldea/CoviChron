% plots parameter posteriors
addpath(genpath(pwd))
close all
load Output/x_e
load Output/parabounds
num_para = 22;
para=x_e(end-num_para+1:end,:,:);
% quantiles
q1=0.025;
q2=0.975;
num_cat=11;
names_para1 =  ["[0-5)"; "[5,10)";"[10,20)";"[20,30)";"[30,40)";"[40-50)";"[50,60)";"[60,70)";"[70,80)";"[80,90)";"90+"];
gammalowidx     =(5:15)'; % hosp rates risk up to age 90+ (first 11 elements of gamma)
rel_post1 = para(15,:,end);
para1 = para(gammalowidx,:,end);
% hosp rates for high/medium risk
para2 = [repmat(para(16,:,end),5,1);repmat(para(17,:,end),2,1);repmat(para(18,:,end),2,1);repmat(para(19,:,end),2,1)].*para1(:,:,end);
rel_post2 = para2(end,:,end);
post = zeros(num_cat,6);
rel = zeros(num_cat,3);
for i=1:num_cat
rel(i,:) = [mean(para2(i,:),2) quantile(para2(i,:),[q1 q2])];
end
% calculate relative means and CIs
for i=1:num_cat
post(i,1)=mean(squeeze(para1(i,:,end)));
post(i,4) = mean(squeeze(para2(i,:,end)));
post(i,2:3)= quantile(squeeze(para1(i,:,end)),[q1 q2]);
post(i,5:6)= quantile(squeeze(para2(i,:,end)),[q1 q2]);
end
post = [post(1:num_cat,:) post(num_cat+1:end,:)];
cap_length = 0.1; % Length of end caps for confidence intervales
close all
y_pos = 1:num_cat;
shif = 0.25; % shift upward text
c=10;
post=c*post;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PANEL A: Hospitalization rate estimates for low risk relative to
% 90+ low risk
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
fo=15; % font size


figure(1);
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
hold on;
box on;

for i=1:num_cat
    line([post(i,2);post(i,3)],[i;i], 'Color',rgb('CornFlowerBlue'),'LineWidth',3); hold on;
    line([post(i,2);post(i,2)],[i-cap_length;i+cap_length], 'Color',rgb('CornFlowerBlue'),'LineWidth',3); hold on;
    line([post(i,3);post(i,3)],[i-cap_length;i+cap_length], 'Color',rgb('CornFlowerBlue'),'LineWidth',3); hold on;
    
end
xline(1, 'b--', 'LineWidth', 2,'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left'); 
plot(post(:,1), 1:num_cat, '--', 'Color', rgb('CornFlowerBlue'),'LineWidth',2);           % plot original points and smooth curve

scatter(post(:,1),y_pos,30,'filled','Color', 'b','LineWidth',5,'MarkerEdgeColor','b'); hold on;
hold on;
%plot(post(:,1),y_pos,'b-', 'LineWidth',1);hold on;
shifx=0.005;
for i = 1:num_cat
    %if i>3
    %text(post(i,1)-0.03, y_pos(i)+shif, sprintf('%.2f (%.2f-%.2f)', post(i,1), post(i,2),post(i,3)), ...
    %     'FontSize', fo, 'Color', 'k');
    %else
    %text(post(i,1), y_pos(i)+shif, sprintf('%.3f (%.3f-%.3f) ', post(i,1), post(i,2),post(i,3)), ...
    %     'FontSize', fo, 'Color', 'k');    
    %end
    if i>7
    text(post(i,1)-2*shifx, y_pos(i)-shif, sprintf('%.3f ', post(i,1)),  ...
         'FontSize', fo, 'Color', rgb('CornFlowerBlue'));
    else
    text(post(i,1)-shifx, y_pos(i)-shif, sprintf('%.3f  ', post(i,1)),  ...
         'FontSize', fo, 'Color', rgb('CornFlowerBlue'));    
    end
     
end
yticks(1:num_cat);
ylim([1 num_cat+0.5]);
xticklabels([]);
xlim([-0.03 0.3]);
yticklabels(names_para1);
title('A. Low risk: hospitalization rates relative to 90+');

ylabel('Age group');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PANEL B: Hospitalization rate estimates for high/medium risk relative to
% 90+ high/medium risk
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
hold on;
box on;
for i=1:num_cat
    line([post(i,5);post(i,6)],[i;i], 'Color',rgb('Orange'),'LineWidth',3); hold on;
    line([post(i,5);post(i,5)],[i-cap_length;i+cap_length], 'Color',rgb('Orange'),'LineWidth',3); hold on;
    line([post(i,6);post(i,6)],[i-cap_length;i+cap_length], 'Color',rgb('Orange'),'LineWidth',3); hold on;
end
plot(post(:,4), 1:num_cat, '--', 'Color', rgb('Orange'),'LineWidth',2);    
scatter(post(:,4),1:1:num_cat,30,'filled','Color',rgb('DarkOrange'),'LineWidth',5,'MarkerEdgeColor',rgb('DarkOrange'));hold on;
xline(1, '--', 'Color', rgb("DarkOrange"),'LineWidth', 2,'FontSize', 30, 'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left'); 
for i = 1:num_cat
    % if i>4
    % text(post(i,4)-0.03, y_pos(i)+shif, sprintf('%.2f (%.2f-%.2f)', post(i,4), post(i,5),post(i,6)), ...
    %      'FontSize', fo, 'Color', 'k');
    % else
    % text(post(i,4), y_pos(i)+shif, sprintf('%.3f (%.3f-%.3f)', post(i,4), post(i,5),post(i,6)), ...
    %      'FontSize', fo, 'Color', 'k');    
    % 
    % end
    if i>6
    text(post(i,4)-2*shifx, y_pos(i)+shif, sprintf('%.3f', post(i,4)), ...
         'FontSize', fo, 'Color', rgb('Orange'));
    else
    text(post(i,4), y_pos(i)+shif, sprintf('%.3f', post(i,4)), ...
         'FontSize', fo, 'Color', rgb('Orange'));    

    end
end
yticks(1:num_cat);
yticklabels(names_para1);
ylim([0 num_cat+1])
title(' Low and High/medium risk hospitalization rates multiplied by 10');
set(gca, 'FontSize', 30);
ylabel('Age group');
grid("on");
hold off;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% PANEL C: Hospitalization rate estimates for high/medium risk relative to
% low risk
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

para2=[repmat(para(16,:,end),5,1);repmat(para(17,:,end),2,1);repmat(para(18,:,end),2,1);repmat(para(19,:,end),2,1)];
rel = zeros(num_cat,3);
for i=1:num_cat
rel(i,:) = [mean(para2(i,:),2) quantile(para2(i,:),[q1 q2])];
end
y_pos=1:1:num_cat;
figure(3)
set(gcf, 'Units', 'Normalized', 'OuterPosition', [0 0 1 1]);
hold on;
box on;
for i=1:num_cat
    line([rel(i,2);rel(i,3)],[i;i], 'Color',rgb('FireBrick'),'LineWidth',3); hold on;
    line([rel(i,2);rel(i,2)],[i-cap_length;i+cap_length], 'Color',rgb('FireBrick'),'LineWidth',3); hold on;
    line([rel(i,3);rel(i,3)],[i-cap_length;i+cap_length], 'Color',rgb('FireBrick'),'LineWidth',3); hold on;
end
scatter(rel(:,1),1:1:num_cat,30,'filled','Color',rgb('FireBrick'),'LineWidth',5,'MarkerEdgeColor',rgb('FireBrick')); hold on;
ix=[1;6;8;10];
for i = 1:length(ix)
    text(rel(ix(i),1)-0.03, y_pos(ix(i))+shif, sprintf('%.2f (%.2f-%.2f)', rel(ix(i),1), rel(ix(i),2),rel(ix(i),3)), ...
         'FontSize', fo, 'Color', 'k');
     % text(rel(ix(i),2)-0.03, y_pos(ix(i))+0.3, sprintf('%.2f', rel(ix(i),2)), ...
     %      'FontSize', 20, 'Color', 'k', 'FontWeight', 'bold');
     % text(rel(ix(i),3)-0.03, y_pos(ix(i))+0.3, sprintf('%.2f', rel(ix(i),3)), ...
     %      'FontSize', 20, 'Color', 'k', 'FontWeight', 'bold');
end

yticks(1:num_cat+1);
yticklabels(names_para1);
ylim([1 num_cat+0.1])
xlim([1 4])
title('C. High/medium risk: hospitalization rates relative to low risk');
set(gca, 'FontSize', 30);
ylabel('Age group');

hold off;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Table with parameter posteriors susceptibility 
% Table with parameter posteriors hosp. rates
para1 = para(2:4,:,end);
c=10;
post= zeros(3,3);
%para2 = [repmat(para(16,:,end),5,1);repmat(para(17,:,end),2,1);repmat(para(18,:,end),2,1);repmat(para(19,:,end),2,1)].*para1(:,:,end);
for i=1:3
post(i,1)=mean(squeeze(para1(i,:,end)));
post(i,2:3)= quantile(squeeze(para1(i,:,end)),[q1 q2]);
end
fprintf('--------------------------------------------------------\n');
label1=["0-20","20-60","60+"];
lab = ["Mean","2.5\%","97.5\%"];
fprintf('&&%s &%s &%s &%s &%s & %s &%s &%s & %s\n',lab,lab,lab);
for i=1:3
    if i<3
             fprintf('%s& %0.3f & %0.3f & %0.3f\n',label1(i),post(i,1),post(i,2),post(i,3));
    else
  fprintf('%s& %0.4f & %0.4f & %0.4f\n',label1(i),c*post(i,1),c*post(i,2),c*post(i,3));
    end
end
%%%%%%%%%%%%%%%%%%%%%%%%%%
% Table with parameter posteriors hosp. rates
gammalowidx     =(5:15)'; % hosp rates risk up to age 90+ (first 11 elements of gamma)
post= zeros(num_cat,6);
para1 = c*para(gammalowidx,:,end);
para2 = [repmat(para(16,:,end),5,1);repmat(para(17,:,end),2,1);repmat(para(18,:,end),2,1);repmat(para(19,:,end),2,1)].*para1(:,:,end);
for i=1:num_cat
post(i,1)=mean(squeeze(para1(i,:,end)));
post(i,4) = mean(squeeze(para2(i,:,end)));
post(i,2:3)= quantile(squeeze(para1(i,:,end)),[q1 q2]);
post(i,5:6)= quantile(squeeze(para2(i,:,end)),[q1 q2]);
end
fprintf('--------------------------------------------------------\n');
label1=["0-5","5-10","10-20","20-30","30-40","40-50","50-60","60-70","70-80","80-90","90+"];
lab = ["Mean","2.5\%","97.5\%"];
fprintf('&&%s &%s &%s &%s &%s & %s &%s &%s & %s\n',lab,lab,lab);
for i=1:num_cat
             fprintf('%s& %0.3f & %0.3f & %0.3f &  %0.3f & %0.3f & %0.3f  &  %0.3f & %0.3f & %0.3f\n',label1(i),post(i,1),post(i,2),post(i,3),post(i,4),post(i,5),post(i,6),rel(i,1),rel(i,2),rel(i,3));
   
 
end