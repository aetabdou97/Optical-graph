clear 
%close all
clc

%parametres globaux

syms k n L1 L2 a1 b1 a2 b2;

%Matrice de jones des fibres
J1 =  [a1,     b1;
    -conj(b1),conj(a1)];

J2 =  [a2,     b2;
    -conj(b2),conj(a2)];
% Matrice de diffusion des liens  (fibres avec phase et polarisation)
R = [zeros(2),zeros(2),exp(1i*n*k*L1)*J1',zeros(2);
    zeros(2),zeros(2),zeros(2),exp(1i*n*k*L2)*J2';
    exp(1i*n*k*L1)*J1,zeros(2),zeros(2),zeros(2);
    zeros(2),exp(1i*n*k*L2)*J2,zeros(2),zeros(2)];


%Matrice de diffusion des noeuds (coupleur 50:50)
Q= (1/sqrt(2))*[zeros(2),zeros(2),eye(2),1i*eye(2);
                zeros(2),zeros(2),1i*eye(2),eye(2);
                eye(2),1i*eye(2),zeros(2),zeros(2);
                1i*eye(2),eye(2),zeros(2),zeros(2)];

% Calcul du déterminant pour obtenir les résonances
D=Q*R - eye(8);

f_k_sym=det(D); 

% Valeurs numériques pour les longueurs et l’indice optique
L1_val =1; 
L2_vals =[1,sqrt(2),2]; % L2= L2_vals*L1
n_val=1;

% Plage de valeurs pour k (vecteur d’onde)
range_of_k =100; 
precision_of_k  =50;
k_vals = linspace(0,range_of_k,precision_of_k*range_of_k);


% Paramètres de polarisation de la première fibre
theta1 = pi/4; 
phi1 = pi/4;
psi1 = pi/4;
a1_val = cos(phi1) + 1i*sin(phi1)*cos(2*theta1);
b1_val = 1i*exp(-1i*psi1)*sin(2*theta1)*sin(phi1);
% Substitution des valeurs dans la matrice J1
J1_=double(subs(J1,[a1,b1],[a1_val,b1_val]));

tr_Jop=[]; % Stockage des traces J2*J1
Aop=[];% Amplitude du pic de la longueur optique

% Expression symbolique de f(k) après substitution partielle
f_k =subs(f_k_sym,[n,L1,a1,b1],[n_val,L1_val,a1_val,b1_val]);

% Paramètres de la seconde fibre
psi2 = pi/3;
phi2=pi/3;
for theta2 = -pi/2:pi/20:pi/2 %balayage des valeurs sur un des parametres de polarisation
    a2_val = cos(phi2) + 1i*sin(phi2)*cos(2*theta2);
    b2_val = 1i*exp(-1i*psi2)*sin(2*theta2)*sin(phi2);
    J2_=double(subs(J2,[a2,b2],[a2_val,b2_val]));
    tr_Jop =[tr_Jop,trace(J2_*J1_)];
    f_k_1 =subs(f_k,[a2,b2],[a2_val,b2_val]);
    k_zeros = [];
    % figure;
    % tiledlayout(3,1);-+





   
    %recherche des k _resonances
    for i = 1:length(L2_vals)
        L2_val=L2_vals(i);
        f_k_2 =subs(f_k_1,L2,L2_val*L1_val);
        f_k_fun = matlabFunction(f_k_2);
        spectre = [k_vals;-log(abs(f_k_fun(k_vals)))];
        % ax=nexttile;
        % hold(ax,'on');
        % plot(ax,k_vals,spectre(2,:));
        % xlabel('k');
        % ylabel('spectre');
        [pks,locs] = findpeaks(spectre(2,:),spectre(1,:));
    
        k_zeros{end+1}=locs;
    
    
    end
    
    %améliorer la précision des k_zeros
    k_zeros_final = cell(size(L2_vals));
    refine_window = 0.1;  % deltak
    refine_points = 1000;  % nombre de points dans la zone de recherche de précision
    
    for i = 1:length(L2_vals)
        L2_val = L2_vals(i);
        f_k_2 =subs(f_k_1,L2,L2_val*L1_val);
        f_k_fun = matlabFunction(f_k_2);
    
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
    % figure
    % tiledlayout(3,1);
    % 
    % for i = 1:length(L2_vals)
    %     loc =k_zeros{i};
    %     L2_val = L2_vals(i);
    %     ax=nexttile;
    %     hold(ax, 'on');
    %     stem(ax,loc*L1_val,ones(size(loc)));
    %     xlabel('k.L1 (sans unité)');
    %     title(['spectre de résonance pour L1 =' num2str(L2_val) '* L2']);
    % 
    % end
    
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
    
    % n_values = cell(size(L2_vals));
    % for i = 1:length(L2_vals)
    %     n_values{i} = zeros(size(k_vals));
    %     for j = 1:length(k_vals)
    %         n_values{i}(j) = n(k_vals(j), k_zeros_final{i});
    %     end
    % end
    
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
    % figure;
    % tiledlayout(3,1);
    % for i = 1:length(L2_vals)
    %     L2_val = L2_vals(i);
    %     %L=L1_val+L2_val*L1_val;
    %     ax = nexttile;
    %     hold(ax, 'on');
    %     plot(ax,l_vals,abs(G_fluct_values{i}))
    %     xlabel('l');
    %     ylabel('G(l)');
    %     title(['Length spectrum pour L2 = ' num2str(L2_val) ' * L1 et a2 = ' num2str(a2_val)]);
    %     grid on;
    % 
    % end
    
    
    %recherche des pics des longueurs optiques de G_fluct
    pks_G_fluct = cell(size(L2_vals));
    for i = 1:length(L2_vals)
        L2_val = L2_vals(i);
        G_fluct_ = G_fluct_values{i};
        Lops=[];
        results=[];
        for m = 0:range_of_l
            for n = 0:range_of_l
                Lop=m*L1_val + n*L2_val*L1_val;
                if Lop == 0 || Lop>range_of_l || any(abs(Lops - Lop) < 1e-10)
                    continue
                end
                Lops = [Lops, Lop];
                peak_idx = max(1, round(Lop*precision_of_l));
                idx_range = max(1, peak_idx-5):min(length(G_fluct_), peak_idx+5);
                if ~isempty(idx_range)
                    peak_value = max(abs(G_fluct_(idx_range)));
                   
                    results = [results, [Lop; peak_value]];
                end
            end
        end
        [~, sort_idx] = sort(results(1,:));
        results = results(:, sort_idx);
    
        pks_G_fluct{i} = results;
    end
    % Récupérer l’amplitude du  pic  pour chaque valeur de L2
    Aop = [Aop, pks_G_fluct{2}(2,4)];
end

figure;
hold('on')
plot(abs(tr_Jop),Aop,'o')
xlabel('Trace de Jop')
ylabel('Amplitude du pic de la longueur optique pour L2=sqrt(2)*L1')