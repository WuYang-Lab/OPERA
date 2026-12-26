# OPERA with SMR 1.4.3
ifeq ($(OS),Windows_NT)
OUTPUT ?= opera_Linux.exe
EIGEN3_INCLUDE_DIR ?= /ucrt64/include/eigen3
BOOST ?= /ucrt64/include
LDLIBS += -lpsapi
else
OUTPUT ?= opera_Linux
endif
BUILD ?= build
EIGEN3_INCLUDE_DIR ?= /usr/include/eigen3
EIGEN_PATH ?= $(EIGEN3_INCLUDE_DIR)
BOOST ?= /usr/include

CPPFLAGS += -I. -Ismr -I$(EIGEN_PATH) -I$(BOOST) -DEIGEN_NO_DEBUG
CXXFLAGS ?= -O3
CFLAGS ?= -O3
LDFLAGS ?= -static
LDLIBS += -lz
SMR_SOURCES := $(wildcard smr/*.cpp smr/*/*.cpp smr/*/*/*.cpp)
SOURCES := $(SMR_SOURCES) stat.cpp OPERA.cpp OPERA_plot.cpp
OBJECTS := $(addprefix $(BUILD)/,$(SOURCES:.cpp=.o) dcdflib.o ipmpar.o)

.PHONY: all clean
all: $(OUTPUT)

$(OUTPUT): $(OBJECTS)
	$(CXX) -fopenmp $(LDFLAGS) -o $@ $^ $(LDLIBS)

$(BUILD)/%.o: %.cpp
	@mkdir -p $(@D)
	$(CXX) $(CPPFLAGS) $(CXXFLAGS) -std=c++17 -fopenmp -MMD -MP -c $< -o $@

$(BUILD)/%.o: %.c | $(BUILD)
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c $< -o $@

$(BUILD):
	mkdir -p $@

-include $(OBJECTS:.o=.d)

clean:
	$(RM) $(OBJECTS) $(OBJECTS:.o=.d) $(OUTPUT)
