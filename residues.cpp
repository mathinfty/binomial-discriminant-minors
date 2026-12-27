// Independent exact check of Sokal's normalized discriminant.
// C++17. Emits residues of z^L P(1/z) on stdout, one line per prime.
// No input other than n and prime count. Uses 31-bit prime fields and GCC's
// unsigned 128-bit integer.
#include <algorithm>
#ifdef NDEBUG
#error This program requires assertions.
#endif
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
using u = uint32_t;
using w = uint64_t;
using v = vector<u>;
static u p;
static w ip;
void mod(u P) {
  p = P;
  ip = ~w(0) / p;
}
inline u add(u x, u y) {
  x += y;
  return x >= p ? x - p : x;
}
inline u sub(u x, u y) { return x < y ? x + p - y : x - y; }
inline u mul(u x, u y) {
  w z = (w)x * y;
  w q = (__uint128_t(z) * ip) >> 64;
  u r = z - q * p;
  return r >= p ? r - p : r;
}
u powm(u x, int k) {
  u y = 1;
  for (; k; k >>= 1, x = mul(x, x))
    if (k & 1)
      y = mul(y, x);
  return y;
}
u inv(u x) {
  assert(x);
  return powm(x, p - 2);
}
bool prime(u x) {
  for (u d = 2; w(d) * d <= x; d++)
    if (!(x % d))
      return false;
  return true;
}
void ntt(v &a, u root) {
  int N = a.size();
  for (int i = 1, j = 0; i < N; i++) {
    int y = N / 2;
    for (; j & y; y >>= 1)
      j ^= y;
    j ^= y;
    if (i < j)
      swap(a[i], a[j]);
  }
  for (int m = 1; m < N; m *= 2) {
    u step = powm(root, N / (2 * m));
    for (int i = 0; i < N; i += m * 2) {
      u z = 1;
      for (int j = i; j < i + m; j++) {
        u x = a[j], y = mul(a[j + m], z);
        a[j] = add(x, y);
        a[j + m] = sub(x, y);
        z = mul(z, step);
      }
    }
  }
}
// Ordinary Euclidean resultant, squared, used for degree drops only.
u exceptional(v a, v b) {
  u ans = 1;
  while (true) {
    while (!b.empty() && !b.back())
      b.pop_back();
    if (b.empty())
      return 0;
    int m = a.size() - 1, k = b.size() - 1;
    if (!k) {
      ans = mul(ans, powm(b[0], m));
      return mul(ans, ans);
    }
    u t = inv(b[k]);
    for (int i = m; i >= k; i--) {
      u r = mul(a[i], t);
      for (int j = 0; j < k; j++)
        a[i - k + j] = sub(a[i - k + j], mul(b[j], r));
    }
    int h = k - 1;
    while (h >= 0 && !a[h])
      h--;
    if (h < 0)
      return 0;
    ans = mul(ans, powm(b[k], m - h));
    a.resize(h + 1);
    swap(a, b);
  }
}
void invert(v &x) {
  int n = x.size();
  v z(n + 1, 1);
  for (int i = 0; i < n; i++)
    z[i + 1] = mul(z[i], x[i] ? x[i] : 1);
  u b = inv(z[n]);
  for (int i = n - 1; i >= 0; i--)
    if (x[i]) {
      u y = mul(b, z[i]);
      b = mul(b, x[i]);
      x[i] = y;
    }
}
// Evaluate R of degree m=floor(n/2) via Q=x^m (1+x)^(n mod 2) R(x+1/x).
v evaluate(int n, int N, int L) {
  int m = n / 2, d = n * (n - 1) / 2;
  u g = 2;
  while (powm(g, (p - 1) / 2) == 1)
    g++;
  u h = powm(g, (p - 1) / (2 * N)), omega = mul(h, h), coset = mul(g, g);
  assert(powm(omega, N) == 1 && powm(omega, N / 2) == p - 1 &&
         powm(coset, N) != 1);
  // Use explicit binomial coefficients and the reciprocal basis recurrence.
  vector<v> poly(m + 1, v(m + 1));
  poly[0][0] = (n % 2 ? 1 : 2);
  poly[1][0] = (n % 2 ? p - 1 : 0);
  poly[1][1] = 1;
  for (int k = 2; k <= m; k++)
    for (int j = 0; j <= k; j++)
      poly[k][j] = sub(j ? poly[k - 1][j - 1] : 0, poly[k - 2][j]);
  poly[0][0] = 1;
  vector<v> R(m + 1, v(N));
  u binom = 1;
  for (int k = 0; k <= m; k++) {
    u x = mul(binom, powm(g, k * (n - k))), y = powm(h, k * (n - k));
    v c(N);
    for (auto &r : c) {
      r = x;
      x = mul(x, y);
    }
    for (int j = 0; j <= m - k; j++)
      if (u t = poly[m - k][j]) {
        for (int i = 0; i < N; i++)
          R[j][i] = add(R[j][i], mul(t, c[i]));
      }
    binom = mul(mul(binom, n - k), inv(k + 1));
  }
  v norm(N), ans(N), tmp(N), lead(N), quot(N);
  u zz = coset;
  for (int i = 0; i < N; i++) {
    u plus = 0, minus = 0;
    for (int j = m; j >= 0; j--) {
      plus = add(R[j][i], add(plus, plus));
      minus = sub(R[j][i], add(minus, minus));
    }
    norm[i] = mul(powm(n, n), powm(sub(1, zz), d));
    zz = mul(zz, omega);
    ans[i] = mul(plus, minus);
    if (n % 2)
      ans[i] = mul(ans[i], mul(minus, minus));
    if (d % 2)
      ans[i] = sub(0, ans[i]);
  }
  invert(norm);
  for (int i = 0; i < N; i++)
    ans[i] = mul(ans[i], norm[i]);
  auto A = R;
  vector<v> B(m, v(N));
  for (int j = 0; j < m; j++)
    for (int i = 0; i < N; i++)
      B[j][i] = mul(j + 1, A[j + 1][i]);
  v acc(N, 1);
  vector<unsigned char> special(N);
  for (int k = m - 1; k >= 1; k--) {
    for (int i = 0; i < N; i++) {
      lead[i] = B[k][i];
      if (!lead[i])
        special[i] = 1;
    }
    invert(lead);
    // Divide A by B. The generic degrees are k+1 and k.
    for (int i = 0; i < N; i++)
      quot[i] = mul(A[k + 1][i], lead[i]);
    for (int j = 0; j < k; j++)
      for (int i = 0; i < N; i++)
        A[j + 1][i] = sub(A[j + 1][i], mul(quot[i], B[j][i]));
    for (int i = 0; i < N; i++) {
      quot[i] = mul(A[k][i], lead[i]);
      acc[i] = mul(acc[i], mul(B[k][i], B[k][i]));
    }
    for (int j = 0; j < k; j++)
      for (int i = 0; i < N; i++)
        A[j][i] = sub(A[j][i], mul(quot[i], B[j][i]));
    swap(A, B);
  }
  for (int i = 0; i < N; i++) {
    u t = mul(acc[i], B[0][i]), res = mul(t, t);
    if (special[i]) {
      v a(m + 1), b(m);
      for (int j = 0; j <= m; j++)
        a[j] = R[j][i];
      for (int j = 0; j < m; j++)
        b[j] = mul(j + 1, a[j + 1]);
      res = exceptional(a, b);
    }
    ans[i] = mul(ans[i], res);
  }
  ntt(ans, inv(omega));
  u scale = inv(N), gi = inv(coset), eval = 0, value = 1;
  for (int i = 0; i < N; i++) {
    ans[i] = mul(ans[i], scale);
    scale = mul(scale, gi);
    eval = add(eval, ans[i]);
    if (i > L)
      assert(!ans[i]);
  }
  for (int i = 1; i < n; i++)
    value = mul(value, powm(i, i));
  assert(ans[0] == 1 && eval == value);
  ans.resize(L + 1);
  return ans;
}
int main(int argc, char **argv) {
  assert(argc == 3);
  int n = atoi(argv[1]), count = atoi(argv[2]);
  assert(3 <= n && n <= 64 && count > 0);
  int L = n * (n - 1) * (n - 2) / 6, N = 1;
  while (N <= L)
    N *= 2;
  auto start = chrono::steady_clock::now();
  for (u q = 2147483649u - 2 * N; q > (1u << 30) && count > 0; q -= 2 * N) {
    if (!prime(q))
      continue;
    mod(q);
    auto a = evaluate(n, N, L);
    printf("%u", p);
    for (u x : a)
      printf(" %u", x);
    printf("\n");
    fflush(stdout);
    count--;
  }
  assert(!count);
  fprintf(
      stderr, "n=%d, %.3f sec\n", n,
      chrono::duration<double>(chrono::steady_clock::now() - start).count());
}
