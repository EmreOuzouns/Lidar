CC = gcc
CFLAGS = -Wall -O2
LDFLAGS = -lm
TARGET = lidar

all: $(TARGET)

$(TARGET): main.c
	$(CC) $(CFLAGS) main.c -o $(TARGET) $(LDFLAGS)

clean:
	rm -f $(TARGET) $(TARGET).exe

.PHONY: all clean
