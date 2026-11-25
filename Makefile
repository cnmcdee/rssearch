CC      ?= gcc
CFLAGS  ?= -O2 -march=native -Wall -Wextra -Wno-unused-parameter
LDFLAGS ?= -lpthread -lm

all: rssearch

rssearch: rssearch.c
	$(CC) $(CFLAGS) -o $@ rssearch.c $(LDFLAGS)

toy: rssearch
	./rssearch --toy

clean:
	rm -f rssearch

.PHONY: all toy clean
