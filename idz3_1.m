A = [4 -2 2; -2 5 -1; 2 -1 6];
b = [2; 1; 5];
n = 3;

% проверка применимости
if abs(norm(A - A')) > 1e-11
  error("Matrica ne simmetrichna");
endif
for k = 1:n
  printf("minor %d = %g\n", k, det(A(1:k,1:k)));
end

% разложение A = L*L'
L = zeros(n);
for i = 1:n
  for j = 1:i
    s = 0;
    for k = 1:j-1
      s = s + L(i,k)*L(j,k);
    end
    if i == j
      L(i,i) = sqrt(A(i,i) - s);
    else
      L(i,j) = (A(i,j) - s) / L(j,j);
    end
  end
end

printf("Proverka L - nevyazka L*L'=A:  %g\n", norm((A - L*L'), inf));

% L*y = b
y = zeros(n,1);
for i = 1:n
  s = 0;
  for k = 1:i-1
    s = s + L(i,k)*y(k);
  end
  y(i) = (b(i) - s) / L(i,i);
end

% L'*x = y
x = zeros(n,1);
for i = n:-1:1
  s = 0;
  for k = i+1:n
    s = s + L(k,i)*x(k);
  end
  x(i) = (y(i) - s) / L(i,i);
end

disp("L:");
disp(L);
disp("x:");
disp(x);
printf("nevyazka = %g\n", norm((A*x - b), inf));
