// Search primitive pairs |a|<=H, 1<=b<=H with F(a,b) square.
// g++ -O3 -std=c++17 -march=native box.cpp -lgmpxx -lgmp -o box
// Input lines: H c4 c3 c2 c1 c0. Each output block ends with a dot.
#include <algorithm>
#include <array>
#include <cstdint>
#include <gmpxx.h>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using Word = uint64_t;
using Form = array<mpz_class, 5>;
constexpr int B = 64, N = 16;
struct Filter {
  int q, p;
  double density;
  vector<unsigned char> yes;
  vector<Word> masks;
  Filter(int m, int prime, const Form &f) : q(m), p(prime), yes(m * m) {
    int c[5];
    for (int i = 0; i < 5; i++)
      c[i] = mpz_fdiv_ui(f[i].get_mpz_t(), q);
    vector<bool> sq(q);
    for (int i = 0; i < q; i++)
      sq[i * i % q] = true;
    int count = 0;
    for (int b = 0; b < q; b++)
      for (int a = 0; a < q; a++) {
        int y = c[0], v = 1;
        for (int j = 1; j < 5; j++) {
          v = v * b % q;
          y = (y * a + v * c[j]) % q;
        }
        if ((a % p || b % p) && sq[y]) {
          yes[b * q + a] = 1;
          count++;
        }
      }
    density = double(count) / (q * q);
  }
  void build(int H) {
    // Word j contains potential numerators -H+64j through -H+64j+63.
    masks.resize(q * (q + B));
    for (int b = 0; b < q; b++) {
      int a = (q - H % q) % q;
      Word *r = masks.data() + b * (q + B);
      for (int j = 0; j < q; j++) {
        Word w = 0;
        for (int bit = 0; bit < 64; bit++) {
          w |= Word(yes[b * q + a]) << bit;
          if (++a == q)
            a = 0;
        }
        r[j] = w;
      }
      for (int j = 0; j < B; j++)
        r[q + j] = r[j];
    }
  }
};
static void search(int H, const Form &f) {
  vector<bool> keep(H + 1, true), prime(max(H, 311) + 1, true);
  vector<Filter> v;
  for (int p = 2; p < int(prime.size()); p++)
    if (prime[p]) {
      for (int i = 2 * p; i < int(prime.size()); i += p)
        prime[i] = false;
      if (p > 2 && mpz_kronecker_ui(f[0].get_mpz_t(), p) == -1)
        for (int i = p; i <= H; i += p)
          keep[i] = false;
      if (p <= 311)
        v.emplace_back(p == 2   ? 64
                       : p == 3 ? 27
                       : p == 5 ? 25
                       : p == 7 ? 49
                                : p,
                       p, f);
    }
  stable_sort(v.begin(), v.end(),
              [](auto &a, auto &b) { return a.density < b.density; });
  for (int i = 0; i < N; i++)
    v[i].build(H);
  for (int b = 1; b <= H; b++)
    if (keep[b]) {
      const Word *tab[N];
      int off[N] = {}, delta[N], mod[N];
      bool skip = false;
      for (int i = 0; i < N; i++) {
        int m = mod[i] = v[i].q;
        delta[i] = B % m;
        tab[i] = v[i].masks.data() + (b % m) * (m + B);
        if (m <= 64 && tab[i][0] == 0) {
          skip = true;
          break;
        }
      }
      if (skip)
        continue;
      for (int j = 0; j <= 2 * H; j += 64 * B) {
        alignas(64) Word block[B];
        const Word *ptr[N];
        for (int i = 0; i < N; i++) {
          ptr[i] = tab[i] + off[i];
          off[i] += delta[i];
          if (off[i] >= mod[i])
            off[i] -= mod[i];
        }
        Word any = 0;
        for (int k = 0; k < B; k++) {
          Word w = ~Word(0);
#pragma GCC unroll 16
          for (int i = 0; i < N; i++)
            w &= ptr[i][k];
          block[k] = w;
          any |= w;
        }
        if (!any)
          continue;
        for (int k = 0; k < B; k++)
          for (Word w = block[k]; w; w &= w - 1) {
            int a = j + 64 * k + __builtin_ctzll(w) - H;
            if (a > H)
              break;
            size_t i = N;
            for (; i < v.size(); i++) {
              int m = v[i].q;
              if (!v[i].yes[(b % m) * m + (a % m + m) % m])
                break;
            }
            if (i != v.size() || gcd(a, b) != 1)
              continue;
            mpz_class y = f[0], t = 1;
            for (int h = 1; h <= 4; h++) {
              t *= b;
              y = y * a + f[h] * t;
            }
            if (mpz_perfect_square_p(y.get_mpz_t()))
              cout << a << " " << b << " " << sqrt(y) << "\n";
          }
      }
    }
  cout << "." << endl;
}
int main() {
  int h;
  Form f;
  while (cin >> h) {
    if (h < 1 || h > 100000000)
      return 1;
    for (auto &c : f)
      if (!(cin >> c))
        return 1;
    search(h, f);
  }
  return cin.eof() ? 0 : 1;
}
