# Sayram library, examples, and regression tests.
CXX ?= c++
AR ?= ar
PREFIX ?= ./local
EIGEN_INCLUDE ?= /Users/xtao/local/include
LIBRARIES ?= libraries
HDF5_INCLUDE ?= /opt/homebrew/opt/hdf5/include
HDF5_LIBDIR ?= /opt/homebrew/opt/hdf5/lib
HDF5_LIBS ?= -lhdf5

CPPFLAGS += -Iinclude -I$(LIBRARIES)/include -I$(EIGEN_INCLUDE)
APP_CPPFLAGS := -Iexamples -I. -I$(HDF5_INCLUDE)
CXXFLAGS ?= -std=c++20 -O2 -Wall -Wextra -DEIGEN_NO_DEBUG
HDF5_LDFLAGS := -L$(HDF5_LIBDIR)

BUILD_DIR := build/sayram
EXAMPLE_BUILD_DIR := build/examples
SAYRAM2D_BUILD_DIR ?= $(abspath $(LIBRARIES)/build/sayram2d)
SAYRAM2D_OBJS := $(addprefix $(SAYRAM2D_BUILD_DIR)/,ini.o mesh2d.o \
                  boundary_conditions.o solver.o)
SAYRAM2D_STAMP := $(SAYRAM2D_BUILD_DIR)/.objects
SAYRAM_LIB := $(PREFIX)/lib/libsayram.a
SAYRAM2D_SOURCES := $(shell find $(LIBRARIES)/include $(LIBRARIES)/src -type f \
                      \( -name '*.h' -o -name '*.cc' \))

CORE_SRCS := src/mesh3d.cc src/radial_solver.cc \
             src/coordinates/dipole.cc \
             src/coordinates/coordinate_transform.cc
CORE_OBJS := $(CORE_SRCS:src/%.cc=$(BUILD_DIR)/%.o)
APP_SRCS := examples/app/io.cc examples/app/config.cc \
            examples/app/diagnostics.cc
APP_OBJS := $(patsubst examples/%.cc,$(EXAMPLE_BUILD_DIR)/obj/%.o,$(APP_SRCS))
BASIC3D_BIN := examples/basic3d
EXAMPLE_OBJS := $(EXAMPLE_BUILD_DIR)/obj/basic3d.o
EXAMPLE_BINS := $(BASIC3D_BIN)
TEST_NAMES := test_radial_bc test_dipole_coordinates \
              test_rate_conversion test_coordinate_transform \
              test_combined_archive
TEST_BINS := $(addprefix $(BUILD_DIR)/,$(TEST_NAMES))

# HDF5 is needed only by the example objects; it is kept out of the
# numerical library and serial tests.
APP_OBJECTS := $(APP_OBJS) $(EXAMPLE_OBJS)
$(APP_OBJECTS): CPPFLAGS += $(APP_CPPFLAGS)

.PHONY: all lib install examples example basic3d core test \
        clean distclean
all: $(SAYRAM_LIB)
lib: $(SAYRAM_LIB)
core: $(CORE_OBJS)

$(SAYRAM2D_STAMP): $(SAYRAM2D_SOURCES) $(LIBRARIES)/Makefile
	$(MAKE) -C $(LIBRARIES) objects BUILD_DIR=$(SAYRAM2D_BUILD_DIR) \
		EIGEN_INCLUDE=$(EIGEN_INCLUDE)
	@touch $@

# The combined archive contains the 3D core and the 2D objects directly.
$(SAYRAM_LIB): $(SAYRAM2D_STAMP) $(CORE_OBJS) Makefile
	@mkdir -p $(dir $@)
	@rm -f $@.tmp
	$(AR) rcs $@.tmp $(CORE_OBJS) $(SAYRAM2D_OBJS)
	@mv $@.tmp $@

examples: $(EXAMPLE_BINS)

basic3d: $(BASIC3D_BIN)
$(BASIC3D_BIN): $(EXAMPLE_BUILD_DIR)/obj/basic3d.o $(APP_OBJS) $(SAYRAM_LIB)
	$(CXX) $(CXXFLAGS) $^ $(HDF5_LDFLAGS) $(HDF5_LIBS) -o $@

example: examples

$(TEST_BINS): $(BUILD_DIR)/%: $(BUILD_DIR)/tests/%.o $(SAYRAM_LIB)
	$(CXX) $(CXXFLAGS) $^ -o $@

test: $(TEST_BINS)
	@set -e; for test in $(TEST_BINS); do "$$test"; done

$(BUILD_DIR)/%.o: src/%.cc
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

$(EXAMPLE_BUILD_DIR)/obj/%.o: examples/%.cc
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

$(BUILD_DIR)/tests/%.o: tests/%.cc
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

-include $(shell find $(BUILD_DIR) $(EXAMPLE_BUILD_DIR) -name '*.d' 2>/dev/null)

install: $(SAYRAM_LIB)
	@mkdir -p "$(PREFIX)/include/solver2d" "$(PREFIX)/include/coordinates" "$(PREFIX)/lib"
	cp $(LIBRARIES)/include/*.h "$(PREFIX)/include/"
	cp $(LIBRARIES)/include/solver2d/*.h "$(PREFIX)/include/solver2d/"
	cp include/*.h "$(PREFIX)/include/"
	cp include/coordinates/*.h "$(PREFIX)/include/coordinates/"

clean:
	rm -rf $(BUILD_DIR) $(EXAMPLE_BUILD_DIR) $(SAYRAM2D_BUILD_DIR) \
		$(SAYRAM_LIB) $(EXAMPLE_BINS)

distclean: clean
	$(MAKE) -C $(LIBRARIES) distclean
