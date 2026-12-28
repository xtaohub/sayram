# Standalone example build against the Sayram static library.
#
# Build the library first from the repository root:
#
#   make -C .. install
#
# Then build the examples here:
#
#   make
#   make basic3d

CXX ?= c++
EIGEN_INCLUDE ?= /Users/xtao/local/include
HDF5_INCLUDE ?= /opt/homebrew/opt/hdf5/include
HDF5_LIBDIR ?= /opt/homebrew/opt/hdf5/lib
HDF5_LIBS ?= -lhdf5

SAYRAM ?= ../local
BUILD_DIR ?= build
LIB := $(SAYRAM)/lib/libsayram.a

CPPFLAGS := -I$(SAYRAM)/include -I$(EIGEN_INCLUDE)
APP_CPPFLAGS := -I. -I$(SAYRAM) -I$(HDF5_INCLUDE)
CXXFLAGS ?= -std=c++20 -O2 -Wall -Wextra -DEIGEN_NO_DEBUG
HDF5_LDFLAGS := -L$(HDF5_LIBDIR)

BASIC3D_BIN := $(BUILD_DIR)/basic3d
EXAMPLE_OBJS := $(BUILD_DIR)/obj/basic3d.o \
                $(BUILD_DIR)/obj/app/io.o \
                $(BUILD_DIR)/obj/app/config.o \
                $(BUILD_DIR)/obj/app/diagnostics.o

.PHONY: all basic3d clean

all: basic3d

$(LIB):
	@echo "error: $(LIB) not found"
	@echo "build and install it from the repository root with: make -C .. install"
	@exit 1

$(EXAMPLE_OBJS): CPPFLAGS += $(APP_CPPFLAGS)

basic3d: $(BASIC3D_BIN)
$(BASIC3D_BIN): $(BUILD_DIR)/obj/basic3d.o \
                $(BUILD_DIR)/obj/app/io.o \
                $(BUILD_DIR)/obj/app/config.o \
                $(BUILD_DIR)/obj/app/diagnostics.o \
                $(LIB)
	$(CXX) $(CXXFLAGS) $^ $(HDF5_LDFLAGS) $(HDF5_LIBS) -o $@

$(BUILD_DIR)/obj/%.o: %.cc
	@mkdir -p $(dir $@)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -MMD -MP -c $< -o $@

-include $(shell find $(BUILD_DIR)/obj -name '*.d' 2>/dev/null)

clean:
	rm -rf $(BUILD_DIR)
