CC = gcc
CFLAGS = -Wall -Wextra -O2
OBJS = main.o finite_field_arithmetic.o poly.o linalg.o reed_solomon.o \
       welch_berlekamp.o dft.o fast_decoder.o

projet: $(OBJS)
	$(CC) $(CFLAGS) $(OBJS) -o projet

%.o: %.c
	$(CC) $(CFLAGS) -c $< -o $@

clean:
	rm -f *.o projet
