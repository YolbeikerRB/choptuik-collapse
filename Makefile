CC 		 = h5cc
AR 		 ?= ar
CFLAGS 	 ?= -O2 -Wall -Wextra -std=gnu99
CPPFLAGS ?=
CPPFLAGS += -Iinclude
LDFLAGS  ?=
LDLIBS   += -lm

BUILD_DIR 		 ?= build
OBJ_DIR          = obj
LIB_DIR 		 = $(BUILD_DIR)/lib
BIN_DIR 		 = $(BUILD_DIR)/bin

COMMON_SOURCES 	 = $(wildcard codes/common/*.c)
COMMON_OBJECTS	 = $(patsubst codes/%.c,$(OBJ_DIR)/%.o,$(COMMON_SOURCES))
ONE_GRID_SOURCES = codes/1-grid/main.c codes/1-grid/fields.c
ONE_GRID_OBJECTS = $(patsubst codes/%.c,$(OBJ_DIR)/%.o,$(ONE_GRID_SOURCES))
FMR_SOURCES 	 = codes/fmr/main.c codes/fmr/functions.c
FMR_OBJECTS 	 = $(patsubst codes/%.c,$(OBJ_DIR)/%.o,$(FMR_SOURCES))
PG_SOURCES 		 = codes/pg/main.c codes/pg/functions.c
PG_OBJECTS 		 = $(patsubst codes/%.c,$(OBJ_DIR)/%.o,$(PG_SOURCES))
OBJECTS 		 = $(COMMON_OBJECTS) $(ONE_GRID_OBJECTS) $(FMR_OBJECTS) $(PG_OBJECTS)
DEPS 			 = $(OBJECTS:.o=.d)

COMMON_LIBRARY 	 = $(LIB_DIR)/libchoptuik.a
LIBFD_DIR        = ../libfd
LIBFD_LIBRARY    = $(LIBFD_DIR)/build/libfd.a
ONE_GRID 		 = $(BIN_DIR)/mkge-1-grid
FMR 			 = $(BIN_DIR)/mkge-fmr
PG 				 = $(BIN_DIR)/mkge-pg

.PHONY: all 1-grid fmr pg test-1-grid test-fmr test-pg test-families test-parameters test-output test clean

all: $(ONE_GRID) $(FMR) $(PG)

1-grid: $(ONE_GRID)

fmr: $(FMR)

pg: $(PG)

$(ONE_GRID_OBJECTS) $(FMR_OBJECTS) $(PG_OBJECTS) $(COMMON_OBJECTS): CPPFLAGS += -I$(LIBFD_DIR)/include
$(OBJECTS): Makefile

$(OBJ_DIR)/%.o: codes/%.c
	mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@

$(COMMON_LIBRARY): $(COMMON_OBJECTS) Makefile
	mkdir -p $(LIB_DIR)
	rm -f $@
	$(AR) rcs $@ $(COMMON_OBJECTS)

$(LIBFD_LIBRARY): $(LIBFD_DIR)/src/libfd.c $(LIBFD_DIR)/include/libfd.h
	$(MAKE) -C $(LIBFD_DIR)

$(ONE_GRID): $(ONE_GRID_OBJECTS) $(COMMON_LIBRARY) $(LIBFD_LIBRARY)
	mkdir -p $(BIN_DIR)
	$(CC) $(LDFLAGS) -o $@ $(ONE_GRID_OBJECTS) $(COMMON_LIBRARY) $(LIBFD_LIBRARY) $(LDLIBS)

$(OBJ_DIR)/tests/1-grid-fd.o: tests/1-grid-fd.c include/choptuik/grid_1d.h $(LIBFD_DIR)/include/libfd.h Makefile
	mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) -I$(LIBFD_DIR)/include $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/tests/1-grid-fd: $(OBJ_DIR)/tests/1-grid-fd.o $(OBJ_DIR)/1-grid/fields.o $(COMMON_LIBRARY) $(LIBFD_LIBRARY)
	mkdir -p $(dir $@)
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

test-1-grid: $(BUILD_DIR)/tests/1-grid-fd
	./$(BUILD_DIR)/tests/1-grid-fd

$(OBJ_DIR)/tests/fmr-fd.o: tests/fmr-fd.c include/choptuik/fmr.h codes/fmr/fmr_internal.h $(LIBFD_DIR)/include/libfd.h Makefile
	mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) -I$(LIBFD_DIR)/include $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/tests/fmr-fd: $(OBJ_DIR)/tests/fmr-fd.o $(OBJ_DIR)/fmr/functions.o $(COMMON_LIBRARY) $(LIBFD_LIBRARY)
	mkdir -p $(dir $@)
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

test-fmr: $(BUILD_DIR)/tests/fmr-fd
	./$(BUILD_DIR)/tests/fmr-fd

$(OBJ_DIR)/tests/pg-fd.o: tests/pg-fd.c include/choptuik/pg.h $(LIBFD_DIR)/include/libfd.h Makefile
	mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) -I$(LIBFD_DIR)/include $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/tests/pg-fd: $(OBJ_DIR)/tests/pg-fd.o $(OBJ_DIR)/pg/functions.o $(COMMON_LIBRARY) $(LIBFD_LIBRARY)
	mkdir -p $(dir $@)
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

test-pg: $(BUILD_DIR)/tests/pg-fd
	./$(BUILD_DIR)/tests/pg-fd

$(OBJ_DIR)/tests/families-fd.o: tests/families-fd.c include/choptuik/Families.h $(LIBFD_DIR)/include/libfd.h Makefile
	mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) -I$(LIBFD_DIR)/include $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/tests/families-fd: $(OBJ_DIR)/tests/families-fd.o $(COMMON_LIBRARY) $(LIBFD_LIBRARY)
	mkdir -p $(dir $@)
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

test-families: $(BUILD_DIR)/tests/families-fd
	./$(BUILD_DIR)/tests/families-fd

$(OBJ_DIR)/tests/parameters.o: tests/parameters.c include/choptuik/Parameters.h Makefile
	mkdir -p $(dir $@)
	$(CC) $(CPPFLAGS) $(CFLAGS) -c $< -o $@

$(BUILD_DIR)/tests/parameters: $(OBJ_DIR)/tests/parameters.o $(COMMON_LIBRARY)
	mkdir -p $(dir $@)
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

test-parameters: $(BUILD_DIR)/tests/parameters
	./$(BUILD_DIR)/tests/parameters

test-output: all
	python3 tests/output-files.py "$(abspath $(BIN_DIR))"

test: test-1-grid test-fmr test-pg test-families test-parameters test-output
	$(MAKE) -C $(LIBFD_DIR) test

$(FMR): $(FMR_OBJECTS) $(COMMON_LIBRARY) $(LIBFD_LIBRARY)
	mkdir -p $(BIN_DIR)
	$(CC) $(LDFLAGS) -o $@ $(FMR_OBJECTS) $(COMMON_LIBRARY) $(LIBFD_LIBRARY) $(LDLIBS)

$(PG): $(PG_OBJECTS) $(COMMON_LIBRARY) $(LIBFD_LIBRARY)
	mkdir -p $(BIN_DIR)
	$(CC) $(LDFLAGS) -o $@ $(PG_OBJECTS) $(COMMON_LIBRARY) $(LIBFD_LIBRARY) $(LDLIBS)

-include $(DEPS)

clean:
	rm -rf $(BUILD_DIR) $(OBJ_DIR)
