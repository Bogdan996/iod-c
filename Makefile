# iod-c — angles-only Initial Orbit Determination (IOD) library in C.
#
# Build (requires GNU make and a C99 compiler, e.g. gcc / MinGW):
#
#   make            # static library + tests
#   make dll        # shared library (libiod.dll on Windows, libiod.so on Unix)
#   make run-tests  # build and run every test binary
#   make clean
#
# If `make` is not available, compile directly with gcc (see README.md).

CC      ?= gcc
CFLAGS  ?= -Wall -Wextra -O2 -Iinclude -std=c99
LDLIBS  = -lm

SRC_DIR  = src
BUILD_DIR = build
TEST_DIR  = tests

SRCS     = $(wildcard $(SRC_DIR)/*.c)
OBJS     = $(patsubst $(SRC_DIR)/%.c, $(BUILD_DIR)/%.o, $(SRCS))

TEST_SRCS  = $(wildcard $(TEST_DIR)/*.c)
TEST_BINS  = $(patsubst $(TEST_DIR)/%.c, $(BUILD_DIR)/%, $(TEST_SRCS))

LIB   = $(BUILD_DIR)/libiod.a
DLL   = $(BUILD_DIR)/libiod.dll
SO    = $(BUILD_DIR)/libiod.so

.PHONY: all lib dll static tests run-tests clean

all: lib tests

lib: $(LIB)

static: $(LIB)

dll: $(DLL)

$(BUILD_DIR)/%.o: $(SRC_DIR)/%.c | $(BUILD_DIR)
	$(CC) $(CFLAGS) -c $< -o $@

$(BUILD_DIR):
	mkdir -p $(BUILD_DIR)

$(LIB): $(OBJS) | $(BUILD_DIR)
	ar rcs $(LIB) $(OBJS)

$(DLL): $(OBJS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) -shared $(OBJS) -o $(DLL) $(LDLIBS)

$(SO): $(OBJS) | $(BUILD_DIR)
	$(CC) $(CFLAGS) -shared -fPIC $(OBJS) -o $(SO) $(LDLIBS)

$(BUILD_DIR)/test_%: $(TEST_DIR)/test_%.c $(LIB) | $(BUILD_DIR)
	$(CC) $(CFLAGS) $< -L$(BUILD_DIR) -liod -o $@ $(LDLIBS)

tests: $(TEST_BINS)

run-tests: tests
	@for test in $(TEST_BINS); do \
		echo "Running $$test..."; \
		PATH="$(BUILD_DIR):$$PATH" "$$test" || exit $$?; \
	done

clean:
	rm -rf $(BUILD_DIR)
