
#include "../Common/Compilation/ConditionalCompilationConstants.h"

#ifdef USE_OPENGL

#include <omp.h>

#include <chrono>

#include <sb7.h>
#include <vmath.h>
#include <shader.h>

#include <string>
#include <memory>
#include <iostream>

#include "Logger.h"
#include "DateTimeUtils.h"
#include "ExceptionsMacro.h"

#include "CellEngineUseful.h"
#include "CellEngineDataFile.h"
#include "CellEngineConfigData.h"
#include "CellEngineGraphicsExecutionMeasureTimeStatisticsData.h"
#include "CellEngineOpenGLVisualiser.h"
#include "CellEngineParticlesKindsManager.h"
#include "glm/vec3.hpp"

using namespace std;

void CellEngineOpenGLVisualiser::InitExternalData()
{
}

inline void CellEngineOpenGLVisualiser::CreateFramebuffer()
{
    try
    {
        glBindFramebuffer(GL_FRAMEBUFFER, 0);

        glDeleteTextures(1, &ScreenColorTexture);
        glDeleteTextures(1, &ScreenBufferInstanceTexture);
        glDeleteRenderbuffers(1, &ScreenDepthRenderBuffer);
        glDeleteFramebuffers(1, &FrameBufferObject);

        glGenTextures(1, &ScreenColorTexture);
        glBindTexture(GL_TEXTURE_2D, ScreenColorTexture);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_RGBA8, Info.WindowWidth, Info.WindowHeight, 0, GL_RGBA, GL_UNSIGNED_BYTE, nullptr);

        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_LINEAR);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

        glGenTextures(1, &ScreenBufferInstanceTexture);
        glBindTexture(GL_TEXTURE_2D, ScreenBufferInstanceTexture);
        glTexImage2D(GL_TEXTURE_2D, 0, GL_R32UI, Info.WindowWidth, Info.WindowHeight, 0, GL_RED_INTEGER, GL_UNSIGNED_INT, nullptr);

        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MIN_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_MAG_FILTER, GL_NEAREST);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_S, GL_CLAMP_TO_EDGE);
        glTexParameteri(GL_TEXTURE_2D, GL_TEXTURE_WRAP_T, GL_CLAMP_TO_EDGE);

        glGenRenderbuffers(1, &ScreenDepthRenderBuffer);
        glBindRenderbuffer(GL_RENDERBUFFER, ScreenDepthRenderBuffer);
        glRenderbufferStorage(GL_RENDERBUFFER, GL_DEPTH_COMPONENT24, Info.WindowWidth, Info.WindowHeight);

        glGenFramebuffers(1, &FrameBufferObject);

        glBindFramebuffer(GL_FRAMEBUFFER, FrameBufferObject);

        glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT0, GL_TEXTURE_2D, ScreenColorTexture, 0);
        glFramebufferTexture2D(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_TEXTURE_2D, ScreenBufferInstanceTexture, 0);
        glFramebufferRenderbuffer(GL_FRAMEBUFFER, GL_DEPTH_ATTACHMENT, GL_RENDERBUFFER, ScreenDepthRenderBuffer);

        GLenum DrawBuffers[] = { GL_COLOR_ATTACHMENT0, GL_COLOR_ATTACHMENT1 };
        glDrawBuffers(2, DrawBuffers);

        glBindFramebuffer(GL_FRAMEBUFFER, 0);

        glViewport(0, 0, Info.WindowWidth, Info.WindowHeight);
    }
    CATCH("")
}

void CellEngineOpenGLVisualiser::DiagnoseFrameBufferObject() const
{
    try
    {
        glBindFramebuffer(GL_FRAMEBUFFER, FrameBufferObject);

        GLenum status = glCheckFramebufferStatus(GL_FRAMEBUFFER);
        printf("FBO complete: %s\n", status == GL_FRAMEBUFFER_COMPLETE ? "YES" : "NO");

        GLint attachedTex;
        glGetFramebufferAttachmentParameteriv(GL_FRAMEBUFFER, GL_COLOR_ATTACHMENT1, GL_FRAMEBUFFER_ATTACHMENT_OBJECT_NAME, &attachedTex);
        printf("Attached to ATTACHMENT1: %d (should be: %u)\n", attachedTex, ScreenBufferInstanceTexture);

        glBindTexture(GL_TEXTURE_2D, ScreenBufferInstanceTexture);
        GLint texWidth, texHeight;
        glGetTexLevelParameteriv(GL_TEXTURE_2D, 0, GL_TEXTURE_WIDTH,  &texWidth);
        glGetTexLevelParameteriv(GL_TEXTURE_2D, 0, GL_TEXTURE_HEIGHT, &texHeight);
        printf("Texture size: %dx%d (should be: %dx%d)\n", texWidth, texHeight, Info.WindowWidth, Info.WindowHeight);

        GLint drawBuf1;
        glGetIntegerv(GL_DRAW_BUFFER1, &drawBuf1);
        printf("Draw buffer 1: 0x%x (should be: 0x%x)\n", drawBuf1, GL_COLOR_ATTACHMENT1);

        glBindFramebuffer(GL_FRAMEBUFFER, 0);
    }
    CATCH("diagnosing frame buffer object")
}

void CellEngineOpenGLVisualiser::StartUp()
{
    try
    {
        if constexpr (DrawBondsOnePragmaVersion == true)
            LinesPositions.reserve(10'000'000 * 6);
        else
        {
            LinesVertexes.resize(16);
            for (auto& LinesVertexesThread : LinesVertexes)
                LinesVertexesThread.reserve(1'000'000 * 6);
        }
        LinesColors.reserve(10'000'000 * 6);

        GPUParticles.resize(10'000'000);
        GPUAtoms.resize(100'000'000);
        GPUAtomsLocal.resize(100'000'000);

        LoadShadersPhong();

        TextOverlayObject.Init(160, 80, R"(../textures/cp437_9x16.ktx)");

        glGenBuffers(1, &UniformsBuffer);
        glBindBuffer(GL_UNIFORM_BUFFER, UniformsBuffer);
        glBufferData(GL_UNIFORM_BUFFER, sizeof(UniformsBlock), nullptr, GL_DYNAMIC_DRAW);

        AtomGraphicsObject.Load(R"(../objects/sphere.sbm)");
        InitLineVertexes();

        glEnable(GL_CULL_FACE);
        glEnable(GL_DEPTH_TEST);
        glDepthFunc(GL_LEQUAL);

        glGenBuffers(1, &ParticleSSBO);
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, ParticleSSBO);
        glBufferData(GL_SHADER_STORAGE_BUFFER, MAX_PARTICLES * sizeof(GPUParticle), nullptr, GL_DYNAMIC_DRAW);

        glGenBuffers(1, &AtomSSBO);
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, AtomSSBO);
        glBufferData(GL_SHADER_STORAGE_BUFFER, MAX_ATOMS * sizeof(GPUAtom), nullptr, GL_DYNAMIC_DRAW);

        glGenBuffers(1, &ParticlesAtomsBufferSharedBetweenComputeShaderAndVertexShaderSSBO);
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, ParticlesAtomsBufferSharedBetweenComputeShaderAndVertexShaderSSBO);
        glBufferData(GL_SHADER_STORAGE_BUFFER, MAX_PARTICLES * sizeof(UniformsBlock), nullptr, GL_DYNAMIC_DRAW);

        CreateFramebuffer();

        ProjectionMatrixGlobal = vmath::perspective(50.0f, static_cast<float>(Info.WindowWidth) / static_cast<float>(Info.WindowHeight), 0.1f, 10000.0f);

        InitArcBall();

        GetStartCenterPoint();

        glUseProgram(ParticlesAtomsTrianglesShadersProgram);

        glEnable(GL_PROGRAM_POINT_SIZE);
    }
    CATCH("initiation of data for cell visualization")
}

void CellEngineOpenGLVisualiser::LoadMainRenderShaders(const char* VertexShaderFileName, const char* FragmentShaderFileName, GLuint& MainRenderShaderProgram)
{
    try
    {
        const GLuint VertexShader = sb7::shader::Load(VertexShaderFileName, GL_VERTEX_SHADER);
        const GLuint FragmentShader = sb7::shader::Load(FragmentShaderFileName, GL_FRAGMENT_SHADER);

        if (MainRenderShaderProgram)
            glDeleteProgram(MainRenderShaderProgram);

        MainRenderShaderProgram = glCreateProgram();
        glAttachShader(MainRenderShaderProgram, VertexShader);
        glAttachShader(MainRenderShaderProgram, FragmentShader);
        glLinkProgram(MainRenderShaderProgram);

        glDeleteShader(VertexShader);
        glDeleteShader(FragmentShader);
    }
    CATCH_AND_THROW("loading phong shaders for cell visualization")
}

void CellEngineOpenGLVisualiser::LoadComputeShaders(const char* ComputeShaderFileName, GLuint& ComputeShaderProgram)
{
    try
    {
        const GLuint ComputeShader = sb7::shader::Load(ComputeShaderFileName, GL_COMPUTE_SHADER);
        ComputeShaderProgram = glCreateProgram();
        glAttachShader(ComputeShaderProgram, ComputeShader);
        glLinkProgram(ComputeShaderProgram);
        glDeleteShader(ComputeShader);
    }
    CATCH_AND_THROW("loading phong shaders for cell visualization")
}

void CellEngineOpenGLVisualiser::LoadShadersPhong()
{
    try
    {
        LoadComputeShaders(R"(../shaders/per-fragment-phong.cs.glsl)", ComputeShaderProgram);
        LoadMainRenderShaders(R"(../shaders/per-fragment-phong-triangle.vs.glsl)", R"(../shaders/per-fragment-phong-triangle.fs.glsl)", ParticlesAtomsTrianglesShadersProgram);
        LoadMainRenderShaders(R"(../shaders/per-fragment-phong-point.vs.glsl)", R"(../shaders/per-fragment-phong-point.fs.glsl)", ParticlesAtomsPointsShadersProgram);
        LoadMainRenderShaders(R"(../shaders/per-fragment-phong-line.vs.glsl)", R"(../shaders/per-fragment-phong-line.fs.glsl)", ParticlesAtomsBondsLinesShadersProgram);

        Uniforms.DiffuseAlbedo = glGetUniformLocation(ParticlesAtomsTrianglesShadersProgram, "diffuse_albedo");
        Uniforms.SpecularAlbedo = glGetUniformLocation(ParticlesAtomsTrianglesShadersProgram, "specular_albedo");
        Uniforms.SpecularPower = glGetUniformLocation(ParticlesAtomsTrianglesShadersProgram, "specular_power");
    }
    CATCH("loading phong shaders for cell visualization")
}

void CellEngineOpenGLVisualiser::ShutDown()
{
    try
    {
        TextOverlayObject.TearDown();
    }
    CATCH("deleting of data for cell visualization")
}

void CellEngineOpenGLVisualiser::DeleteLineVertexes() const
{
    try
    {
        glDeleteVertexArrays(1, &LineVAO);
        glDeleteBuffers(2, LineDataBuffer);
    }
    CATCH("deleting line vertexes")
}

void CellEngineOpenGLVisualiser::InitLineVertexes()
{
    try
    {
        DeleteLineVertexes();

        glGenVertexArrays(1, &LineVAO);
        glGenBuffers(2, LineDataBuffer);

        glBindVertexArray(LineVAO);

        glBindBuffer(GL_ARRAY_BUFFER, LineDataBuffer[0]);
        glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, 3 * sizeof(float), (void*)0);
        glEnableVertexAttribArray(0);

        glBindBuffer(GL_ARRAY_BUFFER, LineDataBuffer[1]);
        glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, 3 * sizeof(float), (void*)0);
        glEnableVertexAttribArray(1);

        glBindVertexArray(0);
    }
    CATCH("initiation of line vertexes")
}

void CellEngineOpenGLVisualiser::DrawAllFoundBondsBetweenAtoms(const vector<float>& LinesVertexesLocal, const vmath::mat4& ViewMatrix) const
{
    try
    {
        uint32_t NumVertices;
        DrawBondsOnePragmaVersion == true ? NumVertices = LinesPositions.size() / 3 : NumVertices = LinesVertexesLocal.size() / 3;

        glBindBuffer(GL_ARRAY_BUFFER, LineDataBuffer[0]);

        if constexpr (DrawBondsOnePragmaVersion == true)
            glBufferData(GL_ARRAY_BUFFER, LinesPositions.size() * sizeof(float), LinesPositions.data(), GL_DYNAMIC_DRAW);
        else
            glBufferData(GL_ARRAY_BUFFER, LinesVertexesLocal.size() * sizeof(float), LinesVertexesLocal.data(), GL_DYNAMIC_DRAW);

        glBindBuffer(GL_ARRAY_BUFFER, LineDataBuffer[1]);
        glBufferData(GL_ARRAY_BUFFER, LinesColors.size() * sizeof(float), LinesColors.data(), GL_DYNAMIC_DRAW);

        glUseProgram(ParticlesAtomsBondsLinesShadersProgram);

        constexpr int UseMainLineColor = 1;
        glUniform1i(glGetUniformLocation(ParticlesAtomsBondsLinesShadersProgram, "UseMainLineColor"), UseMainLineColor);

        const auto MainLineColor = CellEngineConfigDataObject.MainColorForAllBondsBetweenAtoms;
        glUniform3fv(glGetUniformLocation(ParticlesAtomsBondsLinesShadersProgram, "MainLineColor"), 1, MainLineColor);

        vmath::mat4 MVP = ProjectionMatrixGlobal * ViewMatrix;
        glUniformMatrix4fv(glGetUniformLocation(ParticlesAtomsBondsLinesShadersProgram, "MVP"), 1, GL_FALSE, MVP);

        glBindVertexArray(LineVAO);
        glLineWidth(2.0f);
        glDrawArrays(GL_LINES, 0, NumVertices);
        glBindVertexArray(0);
    }
    CATCH("drawing bonds")
}

void CellEngineOpenGLVisualiser::FindBondsToDraw(const vector<CellEngineAtom>& Atoms, vector<pair<UnsignedInt, UnsignedInt>>& BondsToDraw)
{
    try
    {
        vector<vector<pair<UnsignedInt, UnsignedInt>>> BondsToDrawLocal;
        UnsignedInt NumOfThreads;
        DrawBondsOnePragmaVersion == true ? NumOfThreads = std::thread::hardware_concurrency() : NumOfThreads = 16;

        BondsToDrawLocal.resize(NumOfThreads);

        UnsignedInt AtomObjectIndex1 = 0;
        UnsignedInt AtomObjectIndex2 = 0;

        #pragma omp parallel for collapse(2) num_threads(NumOfThreads) default(none) shared(BondsToDrawLocal, BondsToDraw, Atoms, LoggersManagerObject) private(AtomObjectIndex1, AtomObjectIndex2)
        for (AtomObjectIndex1 = 0; AtomObjectIndex1 < Atoms.size(); AtomObjectIndex1++)
            for (AtomObjectIndex2 = 0; AtomObjectIndex2 < Atoms.size(); AtomObjectIndex2++)
                if (AtomObjectIndex1 != AtomObjectIndex2)
                {
                    const auto& ParticlesCenterObject1 = Atoms[AtomObjectIndex1];
                    const auto& ParticlesCenterObject2 = Atoms[AtomObjectIndex2];
                    const float DiffX = ParticlesCenterObject2.X - ParticlesCenterObject1.X;
                    const float DiffY = ParticlesCenterObject2.Y - ParticlesCenterObject1.Y;
                    const float DiffZ = ParticlesCenterObject2.Z - ParticlesCenterObject1.Z;
                    const float VectorLength = sqrt(DiffX * DiffX + DiffY * DiffY + DiffZ * DiffZ);
                    if (VectorLength < 1.5)
                        BondsToDrawLocal[omp_get_thread_num()].emplace_back(make_pair(AtomObjectIndex1, AtomObjectIndex2));
                }

        for (const auto& BondsToDrawLocalObject : BondsToDrawLocal)
            for (const auto& BondsToDrawObject : BondsToDrawLocalObject)
                BondsToDraw.emplace_back(BondsToDrawObject);
    }
    CATCH("finding bonds")
}

void CellEngineOpenGLVisualiser::FindAllBondsToDrawForParticle(const Particle& ParticleObject, vector<pair<UnsignedInt, UnsignedInt>>& BondsToDraw, const bool DrawBonds, const vmath::mat4& ViewMatrix)
{
    try
    {
        if (DrawBonds == true)
        {
            if (BondsToDraw.empty() == true)
                if (ParticleObject.ListOfAtoms.empty() == false)
                    FindBondsToDraw(ParticleObject.ListOfAtoms, BondsToDraw);

            for (const auto& [BondToDrawObjectFirst, BondToDrawObjectSecond] : BondsToDraw)
            {
                const auto& AtomObject1 = ParticleObject.ListOfAtoms[BondToDrawObjectFirst];
                const auto& AtomObject2 = ParticleObject.ListOfAtoms[BondToDrawObjectSecond];

                if constexpr (DrawBondsOnePragmaVersion == true)
                {
                    LinesPositions.emplace_back(AtomObject1.X - CellEngineConfigDataObject.CameraXPosition - Center.X());
                    LinesPositions.emplace_back(AtomObject1.Y - CellEngineConfigDataObject.CameraYPosition - Center.Y());
                    LinesPositions.emplace_back(AtomObject1.Z - CellEngineConfigDataObject.CameraZPosition - Center.Z());

                    LinesPositions.emplace_back(AtomObject2.X - CellEngineConfigDataObject.CameraXPosition - Center.X());
                    LinesPositions.emplace_back(AtomObject2.Y - CellEngineConfigDataObject.CameraYPosition - Center.Y());
                    LinesPositions.emplace_back(AtomObject2.Z - CellEngineConfigDataObject.CameraZPosition - Center.Z());
                }
                else
                {
                    LinesVertexes[omp_get_thread_num()].emplace_back(AtomObject1.X - CellEngineConfigDataObject.CameraXPosition - Center.X());
                    LinesVertexes[omp_get_thread_num()].emplace_back(AtomObject1.Y - CellEngineConfigDataObject.CameraYPosition - Center.Y());
                    LinesVertexes[omp_get_thread_num()].emplace_back(AtomObject1.Z - CellEngineConfigDataObject.CameraZPosition - Center.Z());
                    LinesVertexes[omp_get_thread_num()].emplace_back(AtomObject2.X - CellEngineConfigDataObject.CameraXPosition - Center.X());
                    LinesVertexes[omp_get_thread_num()].emplace_back(AtomObject2.Y - CellEngineConfigDataObject.CameraYPosition - Center.Y());
                    LinesVertexes[omp_get_thread_num()].emplace_back(AtomObject2.Z - CellEngineConfigDataObject.CameraZPosition - Center.Z());
                }

                if (CellEngineConfigDataObject.UseMainColorForAllBondsBetweenAtoms == false)
                {
                    LinesColors.push_back(AtomObject1.AtomColor.X);
                    LinesColors.push_back(AtomObject1.AtomColor.Y);
                    LinesColors.push_back(AtomObject1.AtomColor.Z);

                    LinesColors.push_back(AtomObject2.AtomColor.X);
                    LinesColors.push_back(AtomObject2.AtomColor.Y);
                    LinesColors.push_back(AtomObject2.AtomColor.Z);
                }
            }
        }
    }
    CATCH("drawing bonds")
}












constexpr UnsignedInt BackSize = 50;
static UnsignedInt StepForScope = 0;

inline bool CellEngineOpenGLVisualiser::CheckDistanceToDrawDetailsInAtomScale(const float XNew, const float YNew, const float ZNew, const float RadiusOfTheThingBeingTested) const
{
    if (CellEngineConfigDataObject.ViewPositionZ >= CellEngineConfigDataObject.Distance - BackSize)
    {
        if (CellEngineConfigDataObject.ShowAtomsInEachPartOfTheCellWhenObserverIsFromOutside == false)
        {
            if (ZNew > CellEngineConfigDataObject.CutZ - RadiusOfTheThingBeingTested)
            {
                const UnsignedInt ViewScope = StepForScope * 50;

                const bool TakeObjectAsVisible = (XNew > CellEngineConfigDataObject.XLowToDrawInAtomScale - ViewScope - RadiusOfTheThingBeingTested && XNew < CellEngineConfigDataObject.XHighToDrawInAtomScale + ViewScope + RadiusOfTheThingBeingTested && YNew > CellEngineConfigDataObject.YLowToDrawInAtomScale - ViewScope - RadiusOfTheThingBeingTested && YNew < CellEngineConfigDataObject.YHighToDrawInAtomScale + ViewScope + RadiusOfTheThingBeingTested);

                if (TakeObjectAsVisible == true)
                {
                    const float AtomDistance = sqrt(((XNew - Center.X()) * (XNew - Center.X())) + ((YNew - Center.Y()) * (YNew - Center.Y())) + ((ZNew - Center.Z()) * (ZNew - Center.Z())));

                    const float minDist = CellEngineConfigDataObject.Distance - 450 - RadiusOfTheThingBeingTested;
                    const float maxDist = CellEngineConfigDataObject.Distance + 450 + RadiusOfTheThingBeingTested;

                    return (AtomDistance > minDist && AtomDistance < maxDist);
                }

                return false;
            }
            else
                return false;
        }
        else
            return true;
    }
    else
        return (ZNew > CellEngineConfigDataObject.ViewPositionZ + CellEngineConfigDataObject.ZLowToDrawInAtomScale - RadiusOfTheThingBeingTested && ZNew < CellEngineConfigDataObject.ViewPositionZ + CellEngineConfigDataObject.ZHighToDrawInAtomScale + RadiusOfTheThingBeingTested && XNew > CellEngineConfigDataObject.XLowToDrawInAtomScale - RadiusOfTheThingBeingTested && XNew < CellEngineConfigDataObject.XHighToDrawInAtomScale + RadiusOfTheThingBeingTested && YNew > CellEngineConfigDataObject.YLowToDrawInAtomScale - RadiusOfTheThingBeingTested && YNew < CellEngineConfigDataObject.YHighToDrawInAtomScale + RadiusOfTheThingBeingTested);
}

inline void CellEngineOpenGLVisualiser::DrawCenterPoint(UniformsBlock* MatrixUniformBlockForVertexShaderPointer, vmath::mat4& ModelMatrix)
{
    try
    {
        ModelMatrix = vmath::translate(0.0f, 0.0f, 0.0f) * vmath::scale(vmath::vec3(0.5, 0.5, 0.5));
        MatrixUniformBlockForVertexShaderPointer->Color = vmath::FromVec4ToVec3(sb7::color::Purple);
    }
    CATCH("drawing center point for data for cell visualization")
}

inline bool CellEngineOpenGLVisualiser::GetFinalVisibilityInModelWorld(const vmath::vec3& AtomPosition, UniformsBlock* MatrixUniformBlockForVertexShaderPointer, const bool CountNewPosition, const bool DrawOutsideBorder, const float RadiusOfTheThingBeingTested) const
{
    try
    {
        if (CountNewPosition == true)
        {
            const float XNew = MatrixUniformBlockForVertexShaderPointer->MoveMatrix[0][0] * (AtomPosition.X() - CellEngineConfigDataObject.CameraXPosition - Center.X()) + MatrixUniformBlockForVertexShaderPointer->MoveMatrix[1][0] * (AtomPosition.Y() - CellEngineConfigDataObject.CameraYPosition - Center.Y()) + MatrixUniformBlockForVertexShaderPointer->MoveMatrix[2][0] * (AtomPosition.Z() + CellEngineConfigDataObject.CameraZPosition - Center.Z());
            const float YNew = MatrixUniformBlockForVertexShaderPointer->MoveMatrix[0][1] * (AtomPosition.X() - CellEngineConfigDataObject.CameraXPosition - Center.X()) + MatrixUniformBlockForVertexShaderPointer->MoveMatrix[1][1] * (AtomPosition.Y() - CellEngineConfigDataObject.CameraYPosition - Center.Y()) + MatrixUniformBlockForVertexShaderPointer->MoveMatrix[2][1] * (AtomPosition.Z() + CellEngineConfigDataObject.CameraZPosition - Center.Z());
            const float ZNew = MatrixUniformBlockForVertexShaderPointer->MoveMatrix[0][2] * (AtomPosition.X() - CellEngineConfigDataObject.CameraXPosition - Center.X()) + MatrixUniformBlockForVertexShaderPointer->MoveMatrix[1][2] * (AtomPosition.Y() - CellEngineConfigDataObject.CameraYPosition - Center.Y()) + MatrixUniformBlockForVertexShaderPointer->MoveMatrix[2][2] * (AtomPosition.Z() + CellEngineConfigDataObject.CameraZPosition - Center.Z());

            if (DrawOutsideBorder == true)
                if (CheckDistanceToDrawDetailsInAtomScale(XNew, YNew, ZNew, RadiusOfTheThingBeingTested) == true)
                {
                    MatrixUniformBlockForVertexShaderPointer->Color = vmath::FromVec4ToVec3(sb7::color::Purple);
                    return true;
                }

            return false;
        }
    }
    CATCH("getting final model position for data for cell visualization")

    return false;
}

inline bool CellEngineOpenGLVisualiser::CreateUniformBlockForVertexShader(const vmath::vec3& Position, const vmath::vec3& Color, const vmath::mat4& ViewMatrix, vmath::mat4& ModelMatrix, const bool CountNewPosition, const bool DrawCenter, const bool DrawOutsideBorder, bool DrawAdditional, const float RadiusOfTheThingBeingTested) const
{
    bool FinalVisibilityInModelWorld = false;

    try
    {
        UniformsBlock UniformsBlockObject;

        const auto start_time = chrono::high_resolution_clock::now();

        UniformsBlockObject.MoveMatrix = ViewMatrix * ModelMatrix;

        const auto stop_time = chrono::high_resolution_clock::now();

        CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForComputingViewAndModelMatrixesByCPUForDrawingParticles += chrono::duration(stop_time - start_time);

        if (DrawAdditional == true)
        {
            FinalVisibilityInModelWorld = GetFinalVisibilityInModelWorld(Position, &UniformsBlockObject, CountNewPosition, DrawOutsideBorder, RadiusOfTheThingBeingTested);
            if (DrawCenter == true)
                DrawCenterPoint(&UniformsBlockObject, ModelMatrix);
        }

        const auto stop_time1 = chrono::high_resolution_clock::now();

        CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForComputingViewAndModelMatrixesAndVisibilityByCPUForDrawingParticles += chrono::duration(stop_time1 - start_time);
    }
    CATCH("rendering object for data for cell visualization")

    return FinalVisibilityInModelWorld;
}

template <class T>
vector3_16 CellEngineOpenGLVisualiser::GetColor(const T& Object, const Particle& ParticleObject, const bool Chosen)
{
    vector3_16 FinalColor{};

    try
    {
        if (Chosen == true)
            FinalColor = CellEngineUseful::GetVector3FormVMathVec3ForColor(vmath::FromVec4ToVec3(sb7::color::Yellow));
        else
            switch (CellEngineConfigDataObject.MakeColorsTypeObject)
            {
                case CellEngineConfigData::MakeColorsType::DrawColorForEveryAtom : FinalColor = Object.AtomColor; break;
                case CellEngineConfigData::MakeColorsType::DrawColorForEveryParticle : FinalColor = ParticleObject.ParticleColor; break;
                case CellEngineConfigData::MakeColorsType::DrawRandomColorForEveryParticleKind : FinalColor = ParticleObject.RandomParticleKindColor; break;
                case CellEngineConfigData::MakeColorsType::DrawRandomColorForEveryUniqueParticle : FinalColor = ParticleObject.UniqueParticleColor; break;
                default : break;
            }
    }
    CATCH("getting color")

    return FinalColor;
}

inline vmath::vec3 CellEngineOpenGLVisualiser::GetSize(const CellEngineAtom& AtomObject)
{
    vmath::vec3 Size;

    try
    {
        switch(CellEngineConfigDataObject.SizeOfAtomsDrawingTypesObject)
        {
            #ifdef EXTENDED_RAM_MEMORY
            case CellEngineConfigData::SizeOfAtomsDrawingTypes::AtomSize : Size = vmath::vec3(AtomObject.SizeXAtom, AtomObject.SizeYAtom, AtomObject.SizeZAtom); break;
            case CellEngineConfigData::SizeOfAtomsDrawingTypes::ParticleSize : Size = vmath::vec3(AtomObject.SizeXParticle, AtomObject.SizeYParticle, AtomObject.SizeZParticle); break;
            #endif
            case CellEngineConfigData::SizeOfAtomsDrawingTypes::AutomaticChangeSize : (CellEngineConfigDataObject.UseMainSizeOfAtoms == true ? Size = vmath::vec3(CellEngineConfigDataObject.MainSizeOfAtom, CellEngineConfigDataObject.MainSizeOfAtom, CellEngineConfigDataObject.MainSizeOfAtom) : Size = vmath::vec3(CellEngineConfigDataObject.SizeOfAtomX, CellEngineConfigDataObject.SizeOfAtomY, CellEngineConfigDataObject.SizeOfAtomZ)); break;
            default : break;
        }
    }
    CATCH("getting size")

    return Size;
}

bool CellEngineOpenGLVisualiser::RenderObject(const CellEngineAtom& AtomObject, const Particle& ParticleObject, const vmath::mat4& ViewMatrix, const bool CountNewPosition, const bool DrawCenter, const bool DrawOutsideBorder, const bool Chosen, const float RadiusOfTheThingBeingTested)
{
    bool FinalVisibilityInModelWorld{};

    try
    {
        const vmath::vec3 AtomPosition = LengthUnit * AtomObject.Position();

        vmath::mat4 ModelMatrix = vmath::translate(AtomPosition.X() - CellEngineConfigDataObject.CameraXPosition - Center.X(), AtomPosition.Y() - CellEngineConfigDataObject.CameraYPosition - Center.Y(), AtomPosition.Z() - CellEngineConfigDataObject.CameraZPosition - Center.Z());

        FinalVisibilityInModelWorld = CreateUniformBlockForVertexShader(AtomPosition, CellEngineUseful::GetVMathVec3FromVector3ForColor(GetColor<CellEngineAtom>(AtomObject, ParticleObject, Chosen)), ViewMatrix, ModelMatrix, CountNewPosition, DrawCenter, DrawOutsideBorder, true, RadiusOfTheThingBeingTested);
    }
    CATCH("rendering object for data for cell visualization")

    return FinalVisibilityInModelWorld;
}

inline void CellEngineOpenGLVisualiser::SetAutomaticParametersForRendering()
{
    try
    {
        if (CellEngineConfigDataObject.ViewPositionZ >= CellEngineConfigDataObject.Distance - BackSize)
        {
            if (CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep == true)
            {
                if (CellEngineConfigDataObject.TypeOfSpace == CellEngineConfigData::TypesOfSpace::VoxelSimulationSpace)
                {
                    CellEngineConfigDataObject.LoadOfAtomsStepX = CellEngineConfigDataObject.LoadOfAtomsStepY = CellEngineConfigDataObject.LoadOfAtomsStepZ = CellEngineConfigDataObject.LoadOfAtomsStep = 2;
                    if (CellEngineConfigDataObject.RenderZAxWithDensity1 == true)
                        CellEngineConfigDataObject.LoadOfAtomsStepZ = CellEngineConfigDataObject.LoadOfAtomsStep - 1;

                    // [V40 2027-01] the chromosome is a thread of more than two million voxels and it is taken straight from the list of
                    // particles, where the step above does not reach it. Seen from outside, every ninth nucleotide is enough.
                    // [V40corrected] only while the program is allowed to choose it - a number chosen by hand in the menu is left alone
                    if (CellEngineConfigDataObject.AutomaticChangeOfLoadOfNucleotidesStep == true)
                        CellEngineConfigDataObject.LoadOfNucleotidesOfDNAAndRNAStep = 7;
                }
                else
                    CellEngineConfigDataObject.LoadOfAtomsStep = 4;
            }
        }
        else
        {
            if (CellEngineConfigDataObject.AutomaticChangeOfLoadAtomsStep == true)
            {
                CellEngineConfigDataObject.LoadOfAtomsStep = 1;
                // [V40 2027-01] near the cell every nucleotide is drawn again, again only while the program is allowed to choose it
                if (CellEngineConfigDataObject.AutomaticChangeOfLoadOfNucleotidesStep == true)
                    CellEngineConfigDataObject.LoadOfNucleotidesOfDNAAndRNAStep = 1;
            }
        }
    }
    CATCH("setting automatic parameters for rendering")
}

inline void CellEngineOpenGLVisualiser::PrepareOpenGLToRenderObjectsOnScene() const
{
    try
    {
        static constexpr GLfloat gray[] = { 0.1f, 0.1f, 0.1f, 0.0f };
        static constexpr GLfloat ones[] = { 1.0f };

        glViewport(0, 0, Info.WindowWidth, Info.WindowHeight);

        glClearBufferfv(GL_COLOR, 0, gray);
        glClearBufferfv(GL_DEPTH, 0, ones);

        const vmath::vec3 BackgroundColor = CellEngineConfigDataObject.BackgroundColors[CellEngineConfigDataObject.ChosenBackgroundColor];
        glClearColor(BackgroundColor.data[0], BackgroundColor.data[1], BackgroundColor.data[2], 0.0f);

        glUniform1f(Uniforms.SpecularPower, CellEngineConfigDataObject.SpecularPower);
        glUniform3fv(Uniforms.SpecularAlbedo, 1, vmath::vec3(CellEngineConfigDataObject.SpecularAlbedo));
    }
    CATCH("preparing opengl to render objects on scene")
}

inline void CellEngineOpenGLVisualiser::LoadShapeOfAtomsWhenChanged()
{
    try
    {
        static int PrevShapesOfAtoms = 1;

        if (CellEngineConfigDataObject.ChosenShapeOfAtoms != PrevShapesOfAtoms)
        {
            switch (CellEngineConfigDataObject.ChosenShapeOfAtoms)
            {
                case 1 : AtomGraphicsObject.Load(R"(../objects/sphere.sbm)"); break;
                case 2 : AtomGraphicsObject.Load(R"(../objects/cube.sbm)"); break;
                case 3 : AtomGraphicsObject.Load(R"(../objects/torus.sbm)"); break;
                default : break;
            }
            PrevShapesOfAtoms = CellEngineConfigDataObject.ChosenShapeOfAtoms;
        }
    }
    CATCH("preparing opengl to render objects on scene")
}

void CellEngineOpenGLVisualiser::CopyMousePositionWhenButtonPressed()
{
    if (PressedRightMouseButtonBool == true)
    {
        MousePositionLocal = MousePosition;
        PressedRightMouseButtonBool = false;
    }
};

void CellEngineOpenGLVisualiser::ComputeInShaderCopyParticlesAndAtomsDataToGPUMemoryAndRender(const vmath::mat4& ViewMatrix)
{
    try
    {
        if constexpr (LogAdditionalInformationAboutParitclesAndAtoms == true)
            LoggersManagerObject.Log(STREAM("P=" << GPUParticles.size() << " " << GPUAtoms.size()));

        glUseProgram(ComputeShaderProgram);

        glUniform1fv(glGetUniformLocation(ComputeShaderProgram, "AtomSize"), 1, &CellEngineConfigDataObject.MainSizeOfAtom);
        glUniform1fv(glGetUniformLocation(ComputeShaderProgram, "CameraXPosition"), 1, &CellEngineConfigDataObject.CameraXPosition);
        glUniform1fv(glGetUniformLocation(ComputeShaderProgram, "CameraYPosition"), 1, &CellEngineConfigDataObject.CameraYPosition);
        glUniform1fv(glGetUniformLocation(ComputeShaderProgram, "CameraZPosition"), 1, &CellEngineConfigDataObject.CameraZPosition);

        glUniform3fv(glGetUniformLocation(ComputeShaderProgram, "Center"), 1, Center);
        glUniformMatrix4fv(glGetUniformLocation(ComputeShaderProgram, "ViewMatrix"), 1, GL_FALSE, ViewMatrix);

        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 0, ParticleSSBO);
        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 1, AtomSSBO);
        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 2, ParticlesAtomsBufferSharedBetweenComputeShaderAndVertexShaderSSBO);

        const auto start_time112 = chrono::high_resolution_clock::now();

        // [V40corrected 2027-01] THE TABLE OF PARTICLES MUST BE CLEANED PAST THE END OF WHAT THIS FRAME WROTE.
        //
        // The compute shader is dispatched in whole groups of 256 threads, (ParticlesOffsetTotal + 255) / 256 of them, so the last group has up
        // to 255 threads with nothing of this frame to do. The shader guards only with "ParticleId >= ParticlesIn.length()", and that length is
        // the LENGTH OF THE WHOLE BUFFER - ten million - not the number of particles written this frame. Those spare threads therefore pick up
        // particles left in the buffer by an EARLIER frame and draw them at whatever place those old particles point to. That is the drawing
        // outside the cell: objects from a frame that is gone.
        //
        // The tail up to the end of the last group is cleared and sent together with the rest, so those threads find particles with no atoms and
        // draw nothing at all.
        const uint32_t NumberOfParticlesSentToTheCard = std::min<uint32_t>(((ParticlesOffsetTotal + 255) / 256) * 256, static_cast<uint32_t>(GPUParticles.size()));

        for (uint32_t IndexOfParticleInTheTail = ParticlesOffsetTotal; IndexOfParticleInTheTail < NumberOfParticlesSentToTheCard; IndexOfParticleInTheTail++)
            GPUParticles[IndexOfParticleInTheTail] = GPUParticle{};

        glBindBuffer(GL_SHADER_STORAGE_BUFFER, ParticleSSBO);
        glBufferSubData(GL_SHADER_STORAGE_BUFFER, 0, NumberOfParticlesSentToTheCard * sizeof(GPUParticle), GPUParticles.data());

        // and the atoms were sent ONE SHORT - with AtomOffsetTotal - 1 the last atom of the frame was never sent and kept whatever an earlier
        // frame had left in its place, and on a frame with nothing to draw at all the subtraction wrapped round to a gigantic size
        glBindBuffer(GL_SHADER_STORAGE_BUFFER, AtomSSBO);
        glBufferSubData(GL_SHADER_STORAGE_BUFFER, 0, AtomOffsetTotal * sizeof(GPUAtom), GPUAtoms.data());

        const auto stop_time112 = chrono::high_resolution_clock::now();

        CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForCopyingParticlesAndAtomsToGPUMemoryForComputations += chrono::duration(stop_time112 - start_time112);

        const auto start_time113 = chrono::high_resolution_clock::now();

        glDispatchCompute((ParticlesOffsetTotal + 255) / 256, 1, 1);
        glMemoryBarrier(GL_SHADER_STORAGE_BARRIER_BIT);

        const auto stop_time113 = chrono::high_resolution_clock::now();

        CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForComputationsOfParticlesInGPUInComputeShader += chrono::duration(stop_time113 - start_time113);

        glBindFramebuffer(GL_FRAMEBUFFER, FrameBufferObject);

        const vmath::vec3 BackgroundColor = CellEngineConfigDataObject.BackgroundColors[CellEngineConfigDataObject.ChosenBackgroundColor];
        glClearColor(BackgroundColor.data[0], BackgroundColor.data[1], BackgroundColor.data[2], 0.0f);


        glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

        constexpr GLuint ClearValue = 0xFFFFFFFF;
        glClearTexImage(ScreenBufferInstanceTexture, 0, GL_RED_INTEGER, GL_UNSIGNED_INT, &ClearValue);

        glEnable(GL_DEPTH_TEST);
        glDepthFunc(GL_LESS);

        if (CellEngineConfigDataObject.DrawBondsBetweenAtoms == true)
        {
            if constexpr (DrawBondsOnePragmaVersion == true)
                DrawAllFoundBondsBetweenAtoms(LinesVertexes[0], ViewMatrix);
            else
                for (UnsignedInt LinesVertexesThreadIndex = 0; LinesVertexesThreadIndex < LinesVertexes.size(); LinesVertexesThreadIndex++)
                    if (LinesVertexes[LinesVertexesThreadIndex].empty() == false)
                        DrawAllFoundBondsBetweenAtoms(LinesVertexes[LinesVertexesThreadIndex], ViewMatrix);
        }

        const auto start_time1 = chrono::high_resolution_clock::now();

        glBindBufferBase(GL_SHADER_STORAGE_BUFFER, 2, ParticlesAtomsBufferSharedBetweenComputeShaderAndVertexShaderSSBO);

        vector<tuple<UnsignedInt, UnsignedInt, UnsignedInt, UnsignedInt, UnsignedInt>> TemporaryRenderedAtomsList;

        if (RenderObjectsBool == true)
        {
            if (CellEngineConfigDataObject.ViewPositionZ <= CellEngineConfigDataObject.Distance + 700)
            {
                glUseProgram(ParticlesAtomsTrianglesShadersProgram);

                glUniformMatrix4fv(glGetUniformLocation(ParticlesAtomsTrianglesShadersProgram, "ProjectionMatrix"), 1, GL_FALSE, ProjectionMatrixGlobal);

                AtomGraphicsObject.RenderSubGraphicObjectTriangles(0, AtomOffsetTotal, 0);
            }
            else
            {
                glUseProgram(ParticlesAtomsPointsShadersProgram);

                glUniformMatrix4fv(glGetUniformLocation(ParticlesAtomsPointsShadersProgram, "ProjectionMatrix"), 1, GL_FALSE, ProjectionMatrixGlobal);

                AtomGraphicsObject.RenderSubGraphicObjectPoints(0, AtomOffsetTotal, 0);
            }
        }

        glBindFramebuffer(GL_DRAW_FRAMEBUFFER, 0);

        glReadBuffer(GL_COLOR_ATTACHMENT0);

        glBlitFramebuffer(0, 0, Info.WindowWidth, Info.WindowHeight, 0, 0, Info.WindowWidth, Info.WindowHeight, GL_COLOR_BUFFER_BIT,GL_LINEAR);

        const auto stop_time1 = chrono::high_resolution_clock::now();

        CellEngineGraphicsExecutionMeasureTimeStatisticsData::ExecutionDurationTimeForDrawingParticles += chrono::duration(stop_time1 - start_time1);

        if (CellEngineConfigDataObject.ShowDetailsOfPickedAtomParticle == true)
        {
            uint32_t ClickedObjectID = 0xFFFFFFFF;

            glBindFramebuffer(GL_READ_FRAMEBUFFER, FrameBufferObject);
            glReadBuffer(GL_COLOR_ATTACHMENT1);

            glReadPixels(static_cast<GLint>(MousePositionLocal.s.X), static_cast<GLint>(static_cast<float>(Info.WindowHeight) - MousePositionLocal.s.Y - 1), 1, 1, GL_RED_INTEGER, GL_UNSIGNED_INT, &ClickedObjectID);

            glBindFramebuffer(GL_READ_FRAMEBUFFER, 0);

            if (PressedRightMouseButton != 1)
                DrawChosenAtomUsingStencilBuffer1(ClickedObjectID);

            if constexpr(LogAdditionalInformationAboutMousePositionAndScreenSize == true)
                LoggersManagerObject.Log(STREAM("C=" << MousePositionLocal.s.X << " " << MousePositionLocal.s.Y << " " << Info.WindowWidth << " " << Info.WindowHeight << " " << ClickedObjectID));
        }
    }
    CATCH("compute in shader and copy particles and atoms data to gpu memory and render")
}

void CellEngineOpenGLVisualiser::Render(double CurrentTime)
{
    try
    {
        CopyMousePositionWhenButtonPressed();

        const auto start_time = chrono::high_resolution_clock::now();

        LoadShapeOfAtomsWhenChanged();

        SetAutomaticParametersForRendering();

        PrepareOpenGLToRenderObjectsOnScene();

        const auto ViewPositionVector = vmath::vec3(CellEngineConfigDataObject.ViewPositionX, CellEngineConfigDataObject.ViewPositionY, CellEngineConfigDataObject.ViewPositionZ);
        const vmath::mat4 ViewMatrix = vmath::lookat(ViewPositionVector, vmath::vec3(0.0f, 0.0f, 0.0f), vmath::vec3(0.0f, 1.0f, 0.0f)) * vmath::rotate(CellEngineConfigDataObject.RotationAngle1, CellEngineConfigDataObject.RotationAngle2, CellEngineConfigDataObject.RotationAngle3) * RotationMatrix;

        UnsignedInt NumberOfFoundParticlesCenterToBeRenderedInAtomDetails = 0;
        UnsignedInt NumberOfAllRenderedAtoms = 0;

        ParticlesOffsetTotal = 0;
        AtomOffsetTotal = 0;
        AtomLocalOffsetTotal = 0;

        if constexpr (DrawBondsOnePragmaVersion == true)
            LinesPositions.clear();
        else
            for (auto& LinesVertexesThread : LinesVertexes)
                LinesVertexesThread.clear();

        LinesColors.clear();
        if (CellEngineConfigDataObject.UseMainColorForAllBondsBetweenAtoms == true)
            LinesColors.resize(6);

        RenderSpace(ViewMatrix);
        FindAndDrawAllBondsBetweenAtoms(ViewMatrix);

        NumberOfAllRenderedAtoms = AtomOffsetTotal;
        NumberOfFoundParticlesCenterToBeRenderedInAtomDetails = ParticlesOffsetTotal;

        ComputeInShaderCopyParticlesAndAtomsDataToGPUMemoryAndRender(ViewMatrix);

        const auto stop_time = chrono::high_resolution_clock::now();

        CellEngineDataFileObjectPointer->ShowNextStructureFromActiveFilm();

        CellEngineConfigDataObject.TimeParametersOfRenderingStr = GetDurationTimeInOneLineStr(start_time, stop_time, "Time of one frame = ", "Exception in measuring time");
        CellEngineConfigDataObject.NumberOfRenderedAtomsParametersOfRenderingStr = "NumberOfFoundParticlesCenter = " + to_string(NumberOfFoundParticlesCenterToBeRenderedInAtomDetails) + " NumberOfAllRenderedAtoms = " + to_string(NumberOfAllRenderedAtoms);
        if (CellEngineConfigDataObject.LogParametersOfRenderingToFile == true)
        {
            LoggersManagerObject.Log(STREAM(CellEngineConfigDataObject.TimeParametersOfRenderingStr));
            LoggersManagerObject.Log(STREAM(CellEngineConfigDataObject.NumberOfRenderedAtomsParametersOfRenderingStr << " ViewZ = " << to_string(CellEngineConfigDataObject.ViewPositionZ) << " CameraZPosition = " << to_string(CellEngineConfigDataObject.CameraZPosition) << " AtomsMainSize = " << to_string(CellEngineConfigDataObject.MainSizeOfAtom) << endl));
        }
    }
    CATCH("rendering cell visualization")
}

static inline void ClearRectangleOnScreen(const GLint XStart, const GLint YStart, const GLsizei  XWidth, const GLsizei YHeight)
{
    try
    {
        glEnable(GL_SCISSOR_TEST);
        glScissor(XStart, YStart, XWidth, YHeight);
        glClear(GL_COLOR_BUFFER_BIT);
        glDisable(GL_SCISSOR_TEST);
    }
    CATCH("filling rectangle on screen")
}

void CellEngineOpenGLVisualiser::PrintAtomDescriptionOnScreen(CellEngineAtom& ChosenAtomObject1, const Particle& ChosenParticleObject1)
{
    try
    {
        TextOverlayObject.Clear();

        string LocalTextStr = CellEngineUseful::AtomDescriptionTextsObject.Texts[0] = string("Name = ") + ChosenAtomObject1.Name + " ResName = " + ChosenAtomObject1.ResName + "S[" + to_string(ChosenParticleObject1.ParticleSectorPos.PosX) + "," + to_string(ChosenParticleObject1.ParticleSectorPos.PosY) + "," + to_string(ChosenParticleObject1.ParticleSectorPos.PosZ) + "]";
        CellEngineUseful::AtomDescriptionTextsObject.Texts[1] = "Chain [" + string(ChosenAtomObject1.Chain) + "]" + "(" + ChosenParticleObject1.Nucleotide + ")";
        CellEngineUseful::AtomDescriptionTextsObject.Texts[1] += " SEQ = [" + ChosenParticleObject1.SequenceStr + "]";
        CellEngineUseful::AtomDescriptionTextsObject.Texts[2] = "ParticleKindId = " + to_string(ChosenParticleObject1.ParticleKindId);
        CellEngineUseful::AtomDescriptionTextsObject.Texts[3] = "Entity Name = [" + GetEntityName(ChosenParticleObject1.ParticleKindId) + "]";
        CellEngineUseful::AtomDescriptionTextsObject.Texts[4] = "Gen Index = [" + to_string(ChosenParticleObject1.GenomeIndex) + "]";
        CellEngineUseful::AtomDescriptionTextsObject.Texts[5] = "Gen Index Prev = [" + to_string(ChosenParticleObject1.GenomeIndexPrev) + "] Gen Index Next = [" + to_string(ChosenParticleObject1.GenomeIndexNext) + "]";
        CellEngineUseful::AtomDescriptionTextsObject.Texts[6] = "Particle Individual Index = [" + to_string(ChosenParticleObject1.ParticleUniqueId) + "]";

        LocalTextStr += " " + CellEngineUseful::AtomDescriptionTextsObject.Texts[1] + " " + CellEngineUseful::AtomDescriptionTextsObject.Texts[2] + " " + CellEngineUseful::AtomDescriptionTextsObject.Texts[3];

        if (CellEngineConfigDataObject.PrintAtomDescriptionOnScreen == true)
        {
            glDisable(GL_CULL_FACE);

            ClearRectangleOnScreen(0, Info.WindowHeight - 16, Info.WindowWidth, 16);

            TextOverlayObject.DrawText(string("ATOM DATA: " + LocalTextStr).c_str(), 0, 0);
            TextOverlayObject.Draw();

            glEnable(GL_CULL_FACE);
        }
    }
    CATCH("printing atom description on screen")
}

string CellEngineOpenGLVisualiser::GetEntityName(const UnsignedInt ParticleKindId)
{
    string EntityName;

    try
    {
        if (const auto EntityIterator = ParticlesKindsManagerObject.ParticlesKinds.find(ParticleKindId); EntityIterator != ParticlesKindsManagerObject.ParticlesKinds.end())
            EntityName = (EntityIterator->second.IdStr.empty() == false ? EntityIterator->second.IdStr + " " + EntityIterator->second.GraphicData.NameFromDataFile : EntityIterator->second.GraphicData.NameFromDataFile);
        else
            EntityName = "";
    }
    CATCH("getting entity name")

    return EntityName;
}

void CellEngineOpenGLVisualiser::SetVisibilityOfAllParticles(const bool VisibleParam)
{
    try
    {
        for (auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds | views::values)
            ParticleKindObject.GraphicData.Visible = VisibleParam;
    }
    CATCH("setting visibility of all particles")
}

void CellEngineOpenGLVisualiser::SetVisibilityOfParticlesExcept(const UnsignedInt ParticleKindId, const bool VisibleParam)
{
    try
    {
        SetVisibilityOfAllParticles(VisibleParam);
        ParticlesKindsManagerObject.GetGraphicParticleKind(ParticleKindId).Visible = !VisibleParam;
    }
    CATCH("setting visibility of particles except")
}

// [V39 2027-01] EVERYTHING VISIBLE EXCEPT THE NUCLEIC ACIDS NAMED - the opposite of SetVisibilityOfParticlesExcept, which leaves only ONE kind
// visible. Here every kind is made visible first and then the DNA, or the RNA, or both, are hidden again.
void CellEngineOpenGLVisualiser::SetVisibilityOfAllParticlesExceptNucleicAcids(const bool HideDNA, const bool HideRNA)
{
    try
    {
        SetVisibilityOfAllParticles(true);

        for (auto& ParticleKindObject : ParticlesKindsManagerObject.ParticlesKinds)
            if ((HideDNA == true && CellEngineUseful::IsDNA(ParticleKindObject.first) == true) || (HideRNA == true && CellEngineUseful::IsRNA(ParticleKindObject.first) == true))
                ParticleKindObject.second.GraphicData.Visible = false;
    }
    CATCH("setting visibility of all particles except the nucleic acids")
}

void CellEngineOpenGLVisualiser::OnKey(const int Key, const int Action)
{
    try
    {
        if (Action)
            switch (Key)
            {
                case GLFW_KEY_F1: CellEngineConfigDataObject.ImGuiDemoWindowMenu = !CellEngineConfigDataObject.ImGuiDemoWindowMenu; break;
                case GLFW_KEY_F12: CellEngineConfigDataObject.ViewChangeUsingLongStep = !CellEngineConfigDataObject.ViewChangeUsingLongStep; break;
                default: break;
            }
    }
    CATCH("executing on Key event for cell visualisation")
}

void CellEngineOpenGLVisualiser::OnMouseWheel(const int Pos)
{
    try
    {
        if (CellEngineConfigDataObject.ViewPositionZ >= CellEngineConfigDataObject.Distance - BackSize)
            StepForScope += static_cast<float>(Pos);

        CellEngineConfigDataObject.ViewPositionZ += static_cast<float>(Pos) * (CellEngineConfigDataObject.ViewChangeUsingLongStep == false ? CellEngineConfigDataObject.ViewZMoveShortStep : CellEngineConfigDataObject.ViewZMoveLongStep);
    }
    CATCH("executing on mouse wheel event for cell visualisation")
}

void CellEngineOpenGLVisualiser::OnMouseButton(const int Button, int Action)
{
    try
    {
        if (Button == 0)
        {
            PressedRightMouseButtonBool = true;
            PressedRightMouseButton++;
            if (PressedRightMouseButton == 1)
            {
                ArcBallPrevRotationMatrix = ArcBallActualRotationMatrix;
                ArcBall->click(&MousePosition);
            }
            else
            if (PressedRightMouseButton == 2)
                PressedRightMouseButton = 0;
        }
    }
    CATCH("executing on mouse Button event for cell visualisation")
}

void CellEngineOpenGLVisualiser::OnMouseMove(const int X, const int Y)
{
    try
    {
        MousePosition.s.X = static_cast<GLfloat>(X);
        MousePosition.s.Y = static_cast<GLfloat>(Y);

        if (PressedRightMouseButton == true)
        {
            Quat4fT ThisQuaternion;
            ArcBall->drag(&MousePosition, &ThisQuaternion);
            Matrix3fSetRotationFromQuat4f(&ArcBallActualRotationMatrix, &ThisQuaternion);
            Matrix3fMulMatrix3f(&ArcBallActualRotationMatrix, &ArcBallPrevRotationMatrix);

            RotationMatrix = vmath::rotate(0.0f, 0.0f, 0.0f);

            RotationMatrix.data[0][0] = ArcBallActualRotationMatrix.s.M00;
            RotationMatrix.data[1][0] = ArcBallActualRotationMatrix.s.M01;
            RotationMatrix.data[2][0] = ArcBallActualRotationMatrix.s.M02;
            RotationMatrix.data[0][1] = ArcBallActualRotationMatrix.s.M10;
            RotationMatrix.data[1][1] = ArcBallActualRotationMatrix.s.M11;
            RotationMatrix.data[2][1] = ArcBallActualRotationMatrix.s.M12;
            RotationMatrix.data[0][2] = ArcBallActualRotationMatrix.s.M20;
            RotationMatrix.data[1][2] = ArcBallActualRotationMatrix.s.M21;
            RotationMatrix.data[2][2] = ArcBallActualRotationMatrix.s.M22;
        }
    }
    CATCH("executing on mouse event for cell visualisation")
}

void CellEngineOpenGLVisualiser::InitArcBall()
{
    try
    {
        Matrix3fSetIdentity(&ArcBallPrevRotationMatrix);
        Matrix3fSetIdentity(&ArcBallActualRotationMatrix);

        ArcBall = make_unique<ArcBallT>(ArcBallT(640.0f, 480.0f));
        ArcBall->setBounds(static_cast<float>(Info.WindowWidth), static_cast<float>(Info.WindowHeight));

        RotationMatrix = vmath::rotate(0.0f, 0.0f, 0.0f);
    }
    CATCH("initiation of arc ball counting data for cell visualisation")
}

void CellEngineOpenGLVisualiser::OnResize(const int Width, const int Height)
{
    try
    {
        sb7::OpenGLApplication::OnResize(Width, Height);

        CreateFramebuffer();

        ProjectionMatrixGlobal = vmath::perspective(50.0f, static_cast<float>(Info.WindowWidth) / static_cast<float>(Info.WindowHeight), 0.1f, 10000.0f);

        ArcBall->setBounds(static_cast<float>(Info.WindowWidth), static_cast<float>(Info.WindowHeight));
    }
    CATCH("executing window resize event - setting bounds of arc ball counting data for cell visualisation")
}

template vector3_16 CellEngineOpenGLVisualiser::GetColor<CellEngineAtom>(const CellEngineAtom& Object, const Particle& ParticleObject, const bool Chosen);

#endif