
#ifndef CELL_ENGINE_OPENGL_VISUALISER_H
#define CELL_ENGINE_OPENGL_VISUALISER_H

#include "../Compilation/ConditionalCompilationConstants.h"

#ifdef USE_OPENGL

#include <sb7.h>
#include <object.h>
#include <sb7textoverlay.h>

#include "ArcBall.h"

constexpr bool DrawBondsOnePragmaVersion = true;
constexpr bool LogAdditionalInformationAboutParitclesAndAtoms = false;
constexpr bool LogAdditionalInformationAboutMousePositionAndScreenSize = false;

struct GPUAtom
{
public:
    float X{};
    float Y{};
    float Z{};
    float ColorR{};
    float ColorG{};
    float ColorB{};
    float _padding1[2]{};
};

struct GPUParticle
{
public:
    uint32_t AtomOffset{};
    uint32_t AtomCount{};
    uint32_t _padding[3]{};
};

struct GPUAtomLocal
{
public:
    UniqueIdUInt64Type Index{};
    UniqueIdUInt64Type AtomOffset{};
    uint16_t ParticleSectorXIndex{};
    uint16_t ParticleSectorYIndex{};
    uint16_t ParticleSectorZIndex{};
};

static constexpr size_t MAX_PARTICLES = 100'000'000;
static constexpr size_t MAX_ATOMS = 100'000'000;

class CellEngineOpenGLVisualiser : public sb7::OpenGLApplication
{
protected:
    uint32_t ParticlesOffsetTotal = 0;
    uint32_t AtomOffsetTotal = 0;
    uint32_t AtomLocalOffsetTotal = 0;
protected:
    std::vector<GPUParticle> GPUParticles{};
    std::vector<GPUAtom> GPUAtoms{};
    std::vector<GPUAtomLocal> GPUAtomsLocal{};
public:
    sb7::GraphicObject AtomGraphicsObject{};
    sb7::TextOverlay TextOverlayObject{};
public:
    GLuint FrameBufferObject{};
    GLuint ScreenColorTexture{};
    GLuint ScreenBufferInstanceTexture{};
    GLuint ScreenDepthRenderBuffer{};
public:
    void CreateFramebuffer();
    void DiagnoseFrameBufferObject() const;
protected:
    GLuint AtomSSBO{};
    GLuint ParticleSSBO{};
    GLuint ParticlesAtomsBufferSharedBetweenComputeShaderAndVertexShaderSSBO{};
private:
    GLuint LineVAO{};
    GLuint LineDataBuffer[2]{};
protected:
    GLuint ComputeShaderProgram = 0;
    GLuint ParticlesAtomsPointsShadersProgram = 0;
    GLuint ParticlesAtomsTrianglesShadersProgram = 0;
    GLuint ParticlesAtomsBondsLinesShadersProgram = 0;
protected:
    Particle ChosenParticleObject{};
    CellEngineAtom ChosenAtomObject{};
    UnsignedInt ChosenAtomObjectIndex{};
protected:
    struct UniformsBlock
    {
        vmath::mat4 MoveMatrix{};
        vmath::vec3 Color{};
        float padding{};
    };
protected:
    std::vector<UniformsBlock> UniformsBlocks{};
    static inline std::mutex UniformsBlocksFullAtomSimulationSpaceMutexObject;
private:
    GLuint UniformsBuffer{};
private:
    struct
    {
        GLint DiffuseAlbedo;
        GLint SpecularAlbedo;
        GLint SpecularPower;
    }
    Uniforms{};
protected:
    vector<vector<float>> LinesVertexes{};
    std::vector<float> LinesPositions{};
    std::vector<float> LinesColors{};
private:
    Matrix3fT ArcBallPrevRotationMatrix{};
    Matrix3fT ArcBallActualRotationMatrix{};
    std::unique_ptr<ArcBallT> ArcBall{};
protected:
    Point2fT MousePosition{};
    Point2fT MousePositionLocal{};
private:
    float LengthUnit = 1;
protected:
    vmath::vec3 Center{};
private:
    vmath::mat4 RotationMatrix{};
private:
    float DistanceAfterCounting{};
protected:
    UnsignedInt PressedRightMouseButton = 0;
    bool PressedRightMouseButtonBool = false;
public:
    bool RenderObjectsBool = true;
public:
    vmath::mat4 ProjectionMatrixGlobal{};
public:
    CellEngineOpenGLVisualiser() = default;
protected:
    void Init(const int WindowWidth, const int WindowHeight) override
    {
        sb7::OpenGLApplication::Init(WindowWidth, WindowHeight);

        static constexpr char title[] = "Cell Engine Visualizer";
        memcpy(Info.Title, title, sizeof(title));
    }
protected:
    void CopyMousePositionWhenButtonPressed();
protected:
    void InitArcBall();
protected:
    void InitExternalData() override;
protected:
    void InitLineVertexes();
    void DeleteLineVertexes() const;
    static void FindBondsToDraw(const std::vector<CellEngineAtom>& Atoms, std::vector<std::pair<UnsignedInt, UnsignedInt>>& BondsToDraw);
    void FindAllBondsToDrawForParticle(const Particle& ParticleObject, std::vector<std::pair<UnsignedInt, UnsignedInt>>& BondsToDraw, bool DrawBonds, const vmath::mat4& ViewMatrix);
    void DrawAllFoundBondsBetweenAtoms(const vector<float>& LinesVertexesLocal, const vmath::mat4& ViewMatrix) const;
public:
    static std::string GetEntityName(UnsignedInt ParticleKindId);
    static void SetVisibilityOfAllParticles(bool VisibleParam);
    static void SetVisibilityOfParticlesExcept(UnsignedInt ParticleKindId, bool VisibleParam);
    // [V39 2027-01] everything visible with the DNA, or the RNA, or both, hidden
    static void SetVisibilityOfAllParticlesExceptNucleicAcids(bool HideDNA, bool HideRNA);
protected:
    void LoadShadersPhong();
    static void LoadMainRenderShaders(const char* VertexShaderFileName, const char* FragmentShaderFileName, GLuint& MainRenderShaderProgram);
    static void LoadComputeShaders(const char* ComputeShaderFileName, GLuint& ComputeShaderProgram);
protected:
    void StartUp() override;
    void ShutDown() override;
public:
    void Render(double CurrentTime) override;
public:
    void ComputeInShaderCopyParticlesAndAtomsDataToGPUMemoryAndRender(const vmath::mat4& ViewMatrix);
public:
    virtual void DrawChosenAtomUsingStencilBuffer1(GLuint ChosenParticleCenterIndex) = 0;
public:
    void OnKey(int Key, int Action) override;
    void OnMouseWheel(int Pos) override;
    void OnMouseButton(int Button, int Action) override;
    void OnMouseMove(int X, int Y) override;
    void OnResize(int Width, int Height) override;
protected:
    static inline vmath::vec3 GetSize(const CellEngineAtom& AtomObject);
    template <class T> static vector3_16 GetColor(const T& Object, const Particle& ParticleObject, bool Chosen);
    static inline void DrawCenterPoint(UniformsBlock*  MatrixUniformBlockForVertexShaderPointer, vmath::mat4& ModelMatrix);
    inline bool GetFinalVisibilityInModelWorld(const vmath::vec3& AtomPosition, UniformsBlock*  MatrixUniformBlockForVertexShaderPointer, bool CountNewPosition, bool DrawOutsideBorder, float RadiusOfTheThingBeingTested = 0.0f) const;
    inline bool CreateUniformBlockForVertexShader(const vmath::vec3& Position, const vmath::vec3& Color, const vmath::mat4& ViewMatrix, vmath::mat4& ModelMatrix, bool CountNewPosition, bool DrawCenter, bool DrawOutsideBorder, bool DrawAdditional, float RadiusOfTheThingBeingTested = 0.0f) const;
    bool RenderObject(const CellEngineAtom& AtomObject, const Particle& ParticleObject, const vmath::mat4& ViewMatrix, bool CountNewPosition, bool DrawCenter, bool DrawOutsideBorder, bool Chosen, float RadiusOfTheThingBeingTested = 0.0f);
    static inline void SetAutomaticParametersForRendering();
    inline void PrepareOpenGLToRenderObjectsOnScene() const;
    inline void LoadShapeOfAtomsWhenChanged();
    void PrintAtomDescriptionOnScreen(CellEngineAtom& ChosenAtomObject1, const Particle& ChosenParticleObject1);
protected:
    virtual void RenderSpace(const vmath::mat4& ViewMatrix) = 0;
    virtual void FindAndDrawAllBondsBetweenAtoms(const vmath::mat4& ViewMatrix) = 0;
protected:
    virtual void GetStartCenterPoint() = 0;
protected:
    // [V34 2027-01] RadiusOfTheThingBeingTested: how big the thing whose ONE point is being tested really is. The full drawing of the voxel
    // space tests a whole block of 64 voxels by a single point, and every test below then answered for that point alone, so a block was thrown
    // away whole although most of it was plainly visible - which is why the chromosome, one thread crossing the whole cell, appeared in slices.
    // The radius widens every test by the size of the thing, so a block is kept whenever ANY part of it could be seen. The default of zero
    // leaves every older call behaving exactly as before.
    [[nodiscard]] inline bool CheckDistanceToDrawDetailsInAtomScale(float XNew, float YNew, float ZNew, float RadiusOfTheThingBeingTested = 0.0f) const;
};

#endif

#endif
