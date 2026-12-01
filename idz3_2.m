A = [2 1 -1; 1 3 2; -1 2 5];
b = [2; 6; 6];
b2 = [0; 0; 0];
n = 3;
eps = 1e-11;

if b2 == [0; 0; 0]
  disp("B2 trivialno - x = [0,0,0]");
  return;
endif

% проверка размерности
if rows(A) ~= columns(A) || rows(A) ~= length(b)
  error("Oshibka: nepravilnaya razmernost");
endif

% проверка симметричности
sym = norm(A - A', inf);
printf("||A - A'|| = %g\n", sym);

if sym > eps
  error("Oshibka: matrica ne simmetrichna");
endif

% проверка главных угловых миноров
printf("\nGlavnye uglovye minory:\n");
for k = 1:n
  minor = det(A(1:k,1:k));
  printf("minor %d = %g\n", k, minor);
endfor

% разложение A = L'*D*L
L = eye(n);
d = zeros(n,1);

for i = 1:n

  s = 0;
  for k = 1:i-1
    s = s + L(k,i)^2 * d(k);
  endfor

  d(i) = A(i,i) - s;

  if abs(d(i)) < eps
    error("Oshibka: nulevoy pivot");
  endif

  for j = i+1:n
    s = 0;
    for k = 1:i-1
      s = s + L(k,i)*d(k)*L(k,j);
    endfor

    L(i,j) = (A(i,j) - s) / d(i);
  endfor

endfor

% проверка разложения
D = diag(d);
decomp_error = norm(A - L'*D*L, inf);

printf("\nProverka razlozheniya:\n");
printf("||A - L'*D*L|| = %g\n", decomp_error);

if decomp_error > eps
  error("Oshibka razlozheniya");
endif

% решение L'*D*y = b
y = zeros(n,1);
y2 = zeros(n,1);

for i = 1:n
  s = 0;
  s2 = 0;
  for k = 1:i-1
    s = s + L(k,i)*d(k)*y(k);
    s2 = s2 + L(k,i)*d(k)*y2(k);
  endfor

  y(i) = (b(i) - s) / d(i);
  y2(i) = (b2(i) - s2) / d(i);
endfor


% проверка прямой подстановки
forward_error = norm(L'*D*y - b, inf);

printf("Proverka pryamoy podstanovki = %g\n", forward_error);

if forward_error > eps
  error("Oshibka pryamoy podstanovki");
endif

% решение L*x = y
x = zeros(n,1);

for i = n:-1:1
  s = 0;
  for k = i+1:n
    s = s + L(i,k)*x(k);
  endfor

  x(i) = y(i) - s;
endfor

% 222решение L*x = y
x2 = zeros(n,1);

for i = n:-1:1
  s = 0;
  for k = i+1:n
    s = s + L(i,k)*x2(k);
  endfor

  x2(i) = y2(i) - s;
endfor

% проверка обратной подстановки
backward_error = norm(L*x - y, inf);

printf("Proverka obratnoy podstanovki = %g\n", backward_error);

if backward_error > eps
  error("Oshibka obratnoy podstanovki");
endif

% вывод результатов
disp("L:");
disp(L);

disp("D:");
disp(D);

disp("d:");
disp(d');

disp("y:");
disp(y);

disp("y2:");
disp(y2);

disp("x:");
disp(x);

disp("x2:");
disp(x2);

% итоговая проверка
residual = norm(A*x - b, inf);

printf("\nNevyazka ||A*x-b|| = %g\n", residual);

if residual > eps
  error("Oshibka: nekorrektnoe reshenie");
else
  disp("Reshenie proverku proshlo.");
endif

