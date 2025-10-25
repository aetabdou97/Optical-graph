                                                                                                          
clear 
close all
clc

%parametres globaux

syms k n L1 L2;

%S -matrix 
% Matrice de diffusion des liens 
R = [0,0,exp(1i*n*k*L1),0;
    0,0,0,exp(1i*n*k*L2);
    exp(1i*n*k*L1),0,0,0;
    0,exp(1i*n*k*L2),0,0];

%Matrice de diffusion des noeuds (coupleur 50:50)
Q= (1/sqrt(2))*[0,0,1,1i;
                0,0,1i,1;
                1,1i,0,0;
                1i,1,0,0];

%Matrice de diffusion des noeuds (coupleur arbitraire )
C= 0.1;
P=  [0,0,sqrt(1-C),1i*sqrt(C);
    0,0,1i*sqrt(C),sqrt(1-C);
    sqrt(1-C),1i*sqrt(C),0,0;
    1i*sqrt(C),sqrt(1-C),0,0];


D=Q*R - eye(4);

%solution numérique du spectre de résonance

f_k_sym=simplify(det(D)); 

L1_val =1;
L2_vals =[1,sqrt(2),2];
n_val=1;
range_of_k =1000;
precision_of_k  =50;
k_vals = linspace(0,range_of_k,precision_of_k*range_of_k);
k_zeros = [];
%figure;
%tiledlayout(3,1);

%recherche des k _resonances
for i = 1:length(L2_vals)
    L2_val=L2_vals(i);
    f_k =subs(f_k_sym,[n,L1,L2],[n_val,L1_val,L2_val*L1_val]);
    f_k_fun=matlabFunction(f_k);

    spectre = [k_vals;-log(abs(f_k_fun(k_vals)))];
    %ax=nexttile;
    %hold(ax,'on');
    %plot(ax,k_vals,spectre(2,:));
    %xlabel('k');
    %ylabel('spectre');
    [pks,locs] = findpeaks(spectre(2,:),spectre(1,:));
  
    k_zeros{end+1}=locs;
    
       
end


%améliorer la précision des k_zeros
k_zeros_final = cell(size(L2_vals));
refine_window = 0.1;  % deltak
refine_points = 1000;  % nombre de points dans la zone de recherche de précision

for i = 1:length(L2_vals)
    L2_val = L2_vals(i);
    f_k = subs(f_k_sym, [n, L1, L2], [n_val, L1_val, L2_val * L1_val]);
    f_k_fun = matlabFunction(f_k);
    
    % Initialize array for refined resonances
    final_resonances = [];
    
    % For each resonance, do a refined search
    for j = 1:length(k_zeros{i})
        k_zero = k_zeros{i}(j);
        
        % Create refined k range around this resonance
        k_refined = linspace(k_zero - refine_window, k_zero + refine_window, refine_points);
        
        % Calculate spectrum for refined range
        spectre_refined = [k_refined; -log(abs(f_k_fun(k_refined)))];
        
        % Find peaks in refined range
        [pks_refined, locs_refined] = findpeaks(spectre_refined(2, :), spectre_refined(1, :));
        
        % If peaks found, take the highest one
        if ~isempty(pks_refined)
            [max_pk, max_idx] = max(pks_refined);
            final_resonances = [final_resonances; locs_refined(max_idx)];
        else
            % If no peak found in refined search, keep original value
            final_resonances = [final_resonances; k_zero];
        end
    end
    k_zeros_final{i} = final_resonances;

end



%plot des résonances
figure
tiledlayout(3,1);

for i = 1:length(L2_vals)
    loc =k_zeros{i}; 
    loc_refined=k_zeros_final{i};
    L2_val = L2_vals(i);
    % ax=nexttile;
    % hold(ax, 'on');
    % %stem(ax,loc*L1_val,ones(size(loc)));
    % stem(ax,loc_refined*L1_val,ones(size(loc_refined)),"o");
    % xlabel('k.L1 (sans unité)');
    % title(['spectre de résonance pour L1 =' num2str(L2_val) '* L2']);

end


% densité d'états et Loi de Weyl 
% Fonction heaviside
g = @(k, kj) double(k >= kj);

% densité d'état n(k) dans tout l'espace des k
n = @(k, resonances) sum(arrayfun(@(kj) g(k, kj), resonances));

% Nweyl
n_weyl= @(k,n,L) n*L*k/(2*pi);

%TF de g_fluct(k) =g(k) -g_weil
G_fluct= @(l,resonances) sum(arrayfun(@(kj) exp(-1i*kj*l), resonances));




%Calcul de n(k) et G(k)pour chaque valeur de L2 

n_values = cell(size(L2_vals));
for i = 1:length(L2_vals)
    n_values{i} = zeros(size(k_vals));
    for j = 1:length(k_vals)
        n_values{i}(j) = n(k_vals(j), k_zeros_final{i});
    end
end

G_fluct_values = cell(size(L2_vals));
range_of_l = 15;
precision_of_l=1000;
l_vals =linspace(0,range_of_l,precision_of_l*range_of_l);

for i = 1:length(L2_vals)
    G_fluct_values{i} = zeros(size(l_vals));
    for j = 1:length(l_vals)
        G_fluct_values{i}(j) = G_fluct(l_vals(j), k_zeros_final{i});
    end

end


% % Plot the functions n(k) and n_weyl(k) n_fluct(k) 
% figure;
% tiledlayout(3,1);
% for i = 1:length(L2_vals)
%     L2_val = L2_vals(i);
%     L=L1_val+L2_val*L1_val;
% 
%     ax = nexttile;
%     hold(ax, 'on');
%     %plot(ax, k_vals, n_values{i});
%     %plot(ax,k_vals,n_weyl(k_vals,1,L));
%     plot(ax,k_vals,n_values{i}-n_weyl(k_vals,1,L));
%     xlabel('k');
%     ylabel('n(k)');
%     title(['n(k) pour L2 = ' num2str(L2_val) ' * L1']);
%     grid on;
% 
% end

% Plot du length spectrum
figure;
tiledlayout(3,1);
for i = 1:length(L2_vals)
    L2_val = L2_vals(i);
    L=L1_val+L2_val*L1_val;
    ax = nexttile;
    hold(ax, 'on');
    plot(ax,l_vals,abs(G_fluct_values{i}))
    xlabel('l');
    ylabel('G(l)');
    title(['Length spectrum pour L2 = ' num2str(L2_val) ' * L1']);
    grid on;

end








% %solution analytique
% 
% eq=simplify(det(D)==0);
% assume(L2==2*L1)
% sol = solve(eq,k);
% simplify(sol);
% disp("solution analytique : ");
% sol;
% 
% 
% 
% eq=simplify(det(D)==0);
% 
% f = sol(2);                   % One of the roots
% f_L1 = subs(f, n, 1);         % Substitute n = 1
% f_func = matlabFunction(f_L1);  % Convert to function
% 
% k_theory= pi/(4* n*L1); %L1= L2
% k_theory =subs(k_theory,n,1);
% k_theory=matlabFunction(k_theory);
% 
% 
% L1_vals = linspace(1, 100, 100);
% tiledlayout(2,1);
% ax1=nexttile;
% 
% plot(ax1,L1_vals, f_func(L1_vals))
% xlabel('L1')
% ylabel('k')
% title('k vs L1 (solution matlab ')
% grid on
% 
% ax2 =nexttile;
% plot(ax2,L1_vals,k_theory(L1_vals))
% xlabel('L1')
% ylabel('k')
% title('k vs L1(solution theorique)')
% grid on
% 