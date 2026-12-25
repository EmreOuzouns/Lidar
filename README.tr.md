[English](README.md) | [Türkçe](README.tr.md)

# Lidar

![CI](https://github.com/EmreOuzouns/Lidar/actions/workflows/ci.yml/badge.svg)

2D LIDAR tarama verilerini C ile işleyen bir komut satırı programı. Ham kutupsal ölçümleri okuyup geçersiz noktaları temizler, kümeler, duvar doğrularını çıkarır ve kesişim köşelerini bulur.

## Pipeline

1. Ham açı ve mesafe verilerini okuyup aralık dışı noktaları eler, 2B Kartezyen `(x, y)` koordinatlara çevirir (`main.c`).
2. DBSCAN ile yakın noktaları kümeler, ayrık gürültü noktalarını dışarıda bırakır.
3. Her küme üzerinde RANSAC çalıştırarak (`1000` iterasyon, `DISTANCE_THRESHOLD = 0.1`, en az `8` inlier) doğru parçalarını `(A, B, C)` çıkarır.
4. En az `60.0` derece açıyla kesişen doğruların kesişim noktalarını hesaplar ve sensör merkezine en yakın köşeyi belirler.

## Derleme ve çalıştırma

`Makefile` veya doğrudan `gcc` ile derleyebilirsiniz:

```bash
make
./lidar
```

Veya:

```bash
gcc -Wall -O2 main.c -o lidar -lm
./lidar
```

## Çıktı örneği

Kümelenmiş noktalar, RANSAC ile bulunan doğrular ve tespit edilen köşeler:

<img width="569" height="546" alt="Lidar Output" src="https://github.com/user-attachments/assets/bbd2cab0-30e1-4779-8d53-09f17623ab1d" />

## Lisans

MIT Lisansı. Ayrıntılar için [LICENSE](LICENSE) dosyasına bakabilirsiniz.
