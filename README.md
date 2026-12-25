[English](README.md) | [Türkçe](README.tr.md)

# Lidar

![CI](https://github.com/EmreOuzouns/Lidar/actions/workflows/ci.yml/badge.svg)

A C command-line tool that processes 2D LiDAR scans. It reads raw polar measurements, filters invalid points, clusters returns, fits wall lines, and finds corner intersections.

## Pipeline

1. Read raw angle and distance pairs, drop out-of-range readings, and convert valid points to 2D Cartesian `(x, y)` coordinates (`main.c`).
2. Cluster nearby points with DBSCAN while ignoring isolated noise.
3. Run RANSAC on each cluster (`1000` iterations, `DISTANCE_THRESHOLD = 0.1`, at least `8` inliers) to extract line segments `(A, B, C)`.
4. Compute intersection points for lines meeting at `60.0` degrees or more and report the corner closest to the sensor origin.

## Build and run

Using `Makefile` or `gcc` directly:

```bash
make
./lidar
```

Or:

```bash
gcc -Wall -O2 main.c -o lidar -lm
./lidar
```

## Sample output

Clustered points, RANSAC line segments, and detected corners:

<img width="569" height="546" alt="Lidar Output" src="https://github.com/user-attachments/assets/bbd2cab0-30e1-4779-8d53-09f17623ab1d" />

## License

MIT License. See [LICENSE](LICENSE).
